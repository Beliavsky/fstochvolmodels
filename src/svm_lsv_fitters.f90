!> Calibration of LSV leverage under fixed Markovian LogSV dynamics:
!>
!> * conditional variance E[sigma^2 | x] on joint (log(S/F), sigma) densities and the one-pass
!>   Markovian projection L(t, x) = sigma_loc(t, x) / (eta sqrt(E[sigma^2 | x])), with explicit
!>   low-density extrapolation, caps and damping (fitters/lsv_projection.py);
!> * the fixed-point calibrator iterating the projection per bucket (fitters/lsv_fixed_point.py);
!> * the parametric calibrator fitting one bounded leverage formula per expiry to Black IVs
!>   by least squares on forward PDE prices (fitters/lsv_parametric.py);
!> * the market adapter normalizing OptionChain bid/ask Black IVs onto a common log(K/F) grid
!>   (fitters/lsv_market.py) and the end-to-end market pipeline with Dupire prefit, parametric
!>   fit, PDE and Monte Carlo replay and acceptance checks (fitters/lsv_market_pipeline.py).
!>
!> Errors that Python raises stop the program here, except inadmissible optimizer trials,
!> which receive penalty residuals as in Python. The least-squares fits use
!> svm_least_squares (projected Levenberg-Marquardt) in place of scipy's trust-region
!> reflective method, so fitted parameters agree with Python to within solver tolerances.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_lsv_fitters
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, cvec_t, interp1, union_sorted, searchsorted_left, linspace
   use svm_bsm, only: bsm_slice_prices, bsm_slice_vegas, bsm_implied_vol
   use svm_option_chain, only: option_chain_t, new_option_chain
   use svm_logsv_params, only: logsv_params_t
   use svm_pde_grids, only: grid1d_t, tensor_grid2d_t, new_grid1d
   use svm_pde_2d, only: pde2d_adi_solver_t, adi_config_t, pde_diagnostics_2d_t
   use svm_pde_pricers, only: local_vol_surface_t, new_local_vol_surface, local_vol_pde_pricer_t, &
                              local_vol_pde_result_t, logsv_pde_pricer_t, logsv_pde_result_t, &
                              parametric_local_vol_t, new_parametric_local_vol, LV_FLAT, LV_SKEW, LV_SMILE, &
                              LV_PRODUCT, LV_WING, COORD_LOG_FORWARD
   use svm_lsv, only: lsv_model_t, new_lsv_model, leverage_surface_t, new_leverage_surface, lsv_advance, &
                      lsv_mc_config_t, lsv_mc_result_t, lsv_mc_price_chain, fixed_log_forward_jump_t
   use svm_least_squares, only: residual_function_t, least_squares, least_squares_result_t
   use svm_dupire, only: call_surface_t, new_call_surface, dupire_recoverer_t, dupire_repair_policy_t, dupire_result_t
   implicit none
   private

   integer, parameter, public :: LOW_DENSITY_NEAREST_VALID = 1, LOW_DENSITY_RAISE = 2
   integer, parameter, public :: COLLOCATION_END = 1, COLLOCATION_MIDPOINT = 2
   integer, parameter, public :: WEIGHTING_UNIFORM = 1, WEIGHTING_VEGA_NORMALIZED = 2, WEIGHTING_LEGACY_ATM = 3
   integer, parameter, public :: QUOTES_OTM = 1, QUOTES_ALL = 2
   integer, parameter :: DEFAULT_LSV_STEPS = 64

   !> LSVProjectionConfig
   type, public :: lsv_projection_config_t
      real(dp) :: density_floor = 1.0e-12_dp
      real(dp) :: leverage_floor = 0.01_dp, leverage_cap = 3.0_dp
      real(dp) :: damping = 1.0_dp
      integer :: low_density_policy = LOW_DENSITY_NEAREST_VALID
      real(dp) :: mass_tolerance = 1.0e-10_dp, negative_mass_tolerance = 1.0e-4_dp
      logical :: quadratic_start = .true.
      integer :: collocation = COLLOCATION_END
   end type lsv_projection_config_t

   !> LSVFixedPointConfig
   type, extends(lsv_projection_config_t), public :: lsv_fixed_point_config_t
      integer :: maximum_iterations = 20
      real(dp) :: relative_tolerance = 1.0e-4_dp, absolute_tolerance = 1.0e-6_dp
   end type lsv_fixed_point_config_t

   !> ConditionalMomentResult
   type, public :: conditional_moment_result_t
      real(dp), allocatable :: marginal(:), second_moment_numerator(:), conditional_second_moment(:)
      logical, allocatable :: low_density_mask(:), invalid_moment_mask(:)
      real(dp) :: total_mass = 0.0_dp, negative_density_mass = 0.0_dp, density_floor = 0.0_dp
   end type conditional_moment_result_t

   !> LeverageUpdateResult
   type, public :: leverage_update_result_t
      real(dp), allocatable :: raw_leverage(:), effective_second_moment(:), bounded_leverage(:), accepted_leverage(:)
      logical, allocatable :: extrapolated_mask(:), capped_mask(:)
      real(dp) :: damping = 1.0_dp, volatility_scale = 1.0_dp
   end type leverage_update_result_t

   !> LSVProjectionSlice
   type, public :: lsv_projection_slice_t
      real(dp), allocatable :: propagation_leverage(:)
      real(dp) :: terminal_time = 0.0_dp
      real(dp), allocatable :: terminal_density(:, :)
      type(conditional_moment_result_t) :: conditional_moments
      type(leverage_update_result_t) :: leverage_update
      type(pde_diagnostics_2d_t), allocatable :: diagnostics(:), collocation_diagnostics(:)
      real(dp), allocatable :: collocation_leverage(:)
   end type lsv_projection_slice_t

   !> LSVRepricingSlice
   type, public :: lsv_repricing_slice_t
      real(dp) :: ttm = 0.0_dp, forward = 0.0_dp, discount_factor = 1.0_dp
      real(dp), allocatable :: strikes(:), model_prices(:), target_prices(:), model_ivols(:), target_ivols(:)
      character(len=2), allocatable :: option_types(:)
      real(dp) :: density_mass = 0.0_dp, negative_mass = 0.0_dp
   end type lsv_repricing_slice_t

   !> SequentialLSVProjectionResult
   type, public :: lsv_projection_result_t
      type(lsv_model_t) :: model
      type(lsv_projection_slice_t), allocatable :: slices(:)
      type(lsv_repricing_slice_t), allocatable :: repricing(:)
   end type lsv_projection_result_t

   !> SequentialLSVProjector
   type, public :: lsv_projector_t
      type(tensor_grid2d_t) :: grid
      type(lsv_projection_config_t) :: config
      type(adi_config_t) :: adi = adi_config_t(theta=1.0_dp)
   contains
      procedure :: project => projector_project
   end type lsv_projector_t

   !> LSVFixedPointIteration and LSVFixedPointSlice
   type, public :: lsv_fixed_point_iteration_t
      type(lsv_projection_slice_t) :: projection
      real(dp) :: maximum_absolute_residual = 0.0_dp, maximum_relative_residual = 0.0_dp
      logical :: converged = .false.
   end type lsv_fixed_point_iteration_t

   type, public :: lsv_fixed_point_slice_t
      real(dp) :: start_time = 0.0_dp
      real(dp), allocatable :: start_density(:, :)
      type(lsv_fixed_point_iteration_t), allocatable :: iterations(:)
   end type lsv_fixed_point_slice_t

   type, public :: lsv_fixed_point_result_t
      type(lsv_model_t) :: model
      type(lsv_fixed_point_slice_t), allocatable :: slices(:)
      type(lsv_repricing_slice_t), allocatable :: repricing(:)
   end type lsv_fixed_point_result_t

   !> LSVFixedPointCalibrator
   type, public :: lsv_fixed_point_calibrator_t
      type(tensor_grid2d_t) :: grid
      type(lsv_fixed_point_config_t) :: config
      type(adi_config_t) :: adi = adi_config_t(theta=1.0_dp)
   contains
      procedure :: calibrate => fixed_point_calibrate
   end type lsv_fixed_point_calibrator_t

   !> shared state of one projection or fixed-point run (_LSVProjectionRun)
   type :: projection_run_t
      type(tensor_grid2d_t) :: grid
      type(lsv_projection_config_t) :: config
      type(adi_config_t) :: adi
      type(lsv_model_t) :: model
      type(local_vol_surface_t) :: target
      type(option_chain_t) :: quotes
      type(pde2d_adi_solver_t) :: solver
      real(dp), allocatable :: times(:), initial_density(:, :), initial_leverage(:)
      integer, allocatable :: target_counts(:), counts(:)
   end type projection_run_t

   !> ImpliedVolCalibrationTarget: Black IVs(time, strike) on common strikes
   type, public :: implied_vol_target_t
      real(dp), allocatable :: times(:), strikes(:), implied_volatilities(:, :), target_calls(:, :)
      real(dp) :: forward = 1.0_dp, discount_factor = 1.0_dp
   end type implied_vol_target_t

   !> LSVParametricCalibrationConfig
   type, public :: lsv_parametric_config_t
      integer :: family = LV_PRODUCT
      real(dp) :: formula_weight = 0.2_dp
      integer :: weighting = WEIGHTING_VEGA_NORMALIZED
      integer :: maximum_evaluations = 50, prefit_maximum_evaluations = 200
      real(dp) :: optimizer_ftol = 1e-8_dp, optimizer_xtol = 1e-8_dp, optimizer_gtol = 1e-8_dp
      real(dp) :: leverage_floor = 0.01_dp, leverage_cap = 3.0_dp
      real(dp) :: mass_tolerance = 1e-10_dp, negative_mass_tolerance = 1e-4_dp
      logical :: quadratic_start = .true.
   end type lsv_parametric_config_t

   !> LSVCalibrationEvaluation
   type, public :: lsv_calibration_evaluation_t
      real(dp), allocatable :: parameters(:), leverage_values(:), model_calls(:), model_implied_volatilities(:)
      real(dp), allocatable :: weighted_residuals(:), terminal_density(:, :)
      real(dp) :: terminal_time = 0.0_dp, negative_mass = 0.0_dp
   end type lsv_calibration_evaluation_t

   !> LSVParametricSlice
   type, public :: lsv_parametric_slice_t
      real(dp), allocatable :: prefit_parameters(:), initial_parameters(:), weights(:)
      integer :: optimizer_evaluations_count = 0, pde_replays = 0, rejected_trials = 0
      character(len=:), allocatable :: optimizer_message
      real(dp) :: peak_candidate_negative_mass = 0.0_dp, peak_step_negative_mass = 0.0_dp
      type(lsv_calibration_evaluation_t) :: final_evaluation
   end type lsv_parametric_slice_t

   !> LSVParametricCalibrationResult
   type, public :: lsv_parametric_result_t
      type(lsv_model_t) :: model
      type(lsv_parametric_slice_t), allocatable :: slices(:)
   contains
      procedure :: parameter_values => pr_parameter_values
   end type lsv_parametric_result_t

   !> LSVParametricCalibrator
   type, public :: lsv_parametric_calibrator_t
      type(tensor_grid2d_t) :: grid
      type(lsv_parametric_config_t) :: config
      type(adi_config_t) :: adi = adi_config_t(theta=1.0_dp)
   contains
      procedure :: calibrate => parametric_calibrate
   end type lsv_parametric_calibrator_t

   !> prefit of the local-volatility formula to sampled local volatility
   type, extends(residual_function_t) :: prefit_residual_t
      type(lsv_parametric_config_t) :: cfg
      real(dp), allocatable :: x(:), local_vol(:), w(:)
   contains
      procedure :: residual => prefit_residual
   end type prefit_residual_t

   !> weighted Black IV residuals of one leverage-formula trial
   type, extends(residual_function_t) :: slice_residual_t
      type(lsv_parametric_config_t) :: cfg
      type(tensor_grid2d_t) :: grid
      type(lsv_model_t) :: model
      type(pde2d_adi_solver_t) :: solver
      real(dp) :: start_time = 0.0_dp, end = 0.0_dp, penalty = 5.0_dp, forward = 1.0_dp, discount = 1.0_dp
      real(dp), allocatable :: start_density(:, :), payoffs(:, :), strikes(:), market_iv(:), sqrt_weights(:)
      integer :: steps = 1, replays = 0, rejected = 0
      logical :: admissible = .false.
      real(dp) :: peak_negative_mass = 0.0_dp, peak_step_negative_mass = 0.0_dp
      character(len=:), allocatable :: last_reason
   contains
      procedure :: residual => slice_residual
   end type slice_residual_t

   !> MarketQuoteSlice
   type, public :: market_quote_slice_t
      character(len=16) :: slice_id = ''
      real(dp) :: maturity = 0.0_dp, forward = 0.0_dp, discount_factor = 1.0_dp
      real(dp), allocatable :: strikes(:), bid_ivs(:), ask_ivs(:), selected_log_moneyness(:)
      character(len=2), allocatable :: option_types(:)
      integer, allocatable :: selected_indices(:)
   end type market_quote_slice_t

   !> LSVCalibrationInput
   type, public :: lsv_calibration_input_t
      type(market_quote_slice_t), allocatable :: source_slices(:)
      integer :: quote_selection = QUOTES_OTM
      real(dp), allocatable :: log_moneyness(:), bid_ivs(:, :), ask_ivs(:, :)
      type(implied_vol_target_t) :: target
   contains
      procedure :: recover_dupire => ci_recover_dupire
   end type lsv_calibration_input_t

   !> LSVOptionChainAdapter
   type, public :: lsv_option_chain_adapter_t
      type(market_quote_slice_t), allocatable :: source_slices(:)
      integer :: quote_selection = QUOTES_OTM
   contains
      procedure :: common_log_moneyness_grid => ad_common_grid
      procedure :: build_calibration_input => ad_build_input
   end type lsv_option_chain_adapter_t

   !> LSVMarketAcceptanceCriteria
   type, public :: lsv_market_criteria_t
      real(dp) :: max_dupire_repaired_fraction = 0.15_dp, max_pde_target_iv_rmse = 0.02_dp
      real(dp) :: max_pde_mc_iv_rmse = 0.015_dp, max_pde_mass_error = 1.0e-8_dp, max_pde_negative_mass = 2.0e-5_dp
      real(dp) :: max_abs_mc_forward_z = 4.0_dp, min_market_spread_coverage = 0.60_dp
      real(dp) :: max_pde_boundary_mass = -1.0_dp   !< negative: not checked
   end type lsv_market_criteria_t

   !> LSVMarketAcceptance
   type, public :: lsv_market_acceptance_t
      type(lsv_market_criteria_t) :: criteria
      real(dp) :: dupire_repaired_fraction = 0.0_dp, market_spread_coverage = 0.0_dp
      real(dp), allocatable :: pde_target_iv_rmse(:), pde_mc_iv_rmse(:), pde_mass_errors(:), pde_negative_masses(:)
      real(dp), allocatable :: mc_forward_z_scores(:), pde_boundary_masses(:)
   contains
      procedure :: failed_checks => acc_failed_checks
      procedure :: passed => acc_passed
   end type lsv_market_acceptance_t

   !> LSVMarketPriceSlice
   type, public :: lsv_market_price_slice_t
      real(dp), allocatable :: pde_prices(:), mc_prices(:), mc_standard_errors(:), pde_implied_vols(:), mc_implied_vols(:)
   end type lsv_market_price_slice_t

   !> LSVMarketPipelineResult
   type, public :: lsv_market_pipeline_result_t
      type(lsv_calibration_input_t) :: market
      type(dupire_result_t) :: dupire
      type(local_vol_surface_t) :: prefit_local_volatility
      type(lsv_parametric_result_t) :: calibration
      type(lsv_market_price_slice_t), allocatable :: normalized(:), original(:)
      type(logsv_pde_result_t) :: pde
      type(lsv_market_acceptance_t) :: acceptance
   end type lsv_market_pipeline_result_t

   !> LSVMarketPipeline
   type, public :: lsv_market_pipeline_t
      type(lsv_parametric_calibrator_t) :: calibrator
      type(logsv_pde_pricer_t) :: pde_pricer
      type(lsv_mc_config_t) :: mc_config
      type(lsv_market_criteria_t) :: criteria
   contains
      procedure :: run => pipeline_run
   end type lsv_market_pipeline_t

   public :: project_conditional_variance, recover_leverage_slice, density_mass_ok
   public :: new_implied_vol_target, calibration_weights, new_lsv_option_chain_adapter, parametric_bounds

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   ! ---------------------------------------------------------------- projection

   !> whether |mass - 1| and the negative mass are within tolerance (_check_density_mass)
   logical function density_mass_ok(mass, negative_mass, mass_tolerance, negative_tolerance, msg) result(ok)
      real(dp), intent(in) :: mass, negative_mass, mass_tolerance, negative_tolerance
      character(len=:), allocatable, intent(out), optional :: msg
      character(len=120) :: buf
      ok = .true.
      if (.not. is_finite(mass) .or. abs(mass - 1.0_dp) > mass_tolerance) then
         ok = .false.
         write (buf, '(a,es10.3,a,es10.3,a)') 'density mass ', mass, ' exceeds tolerance about one (', mass_tolerance, ')'
      else if (.not. is_finite(negative_mass) .or. negative_mass > negative_tolerance) then
         ok = .false.
         write (buf, '(a,es10.3,a,es10.3)') 'density negative mass ', negative_mass, ' exceeds tolerance ', negative_tolerance
      end if
      if (present(msg)) then
         if (ok) then
            msg = ''
         else
            msg = trim(buf)
         end if
      end if
   end function density_mass_ok

   !> conditional E[sigma^2 | x] of a unit-mass joint density by tensor quadrature
   function project_conditional_variance(grid, density, config) result(r)
      type(tensor_grid2d_t), intent(in) :: grid
      real(dp), intent(in) :: density(:, :)
      type(lsv_projection_config_t), intent(in) :: config
      type(conditional_moment_result_t) :: r
      character(len=:), allocatable :: msg
      integer :: i
      if (grid%y%nodes(1) < 0.0_dp) error stop 'a tensor grid with nonnegative volatility nodes is required'
      if (.not. all(is_finite(density))) error stop 'density must be finite'
      r%total_mass = grid%integrate(density)
      r%negative_density_mass = -grid%integrate(min(density, 0.0_dp))
      if (.not. density_mass_ok(r%total_mass, r%negative_density_mass, config%mass_tolerance, &
                                config%negative_mass_tolerance, msg)) then
         write (*, '(a)') 'LSV projection: '//msg
         error stop 'LSV projection: density check failed'
      end if
      r%marginal = matmul(density, grid%y%weights)
      r%second_moment_numerator = matmul(density, grid%y%weights*grid%y%nodes**2)
      r%low_density_mask = r%marginal <= config%density_floor
      allocate (r%conditional_second_moment(size(r%marginal)))
      do i = 1, size(r%marginal)
         if (r%low_density_mask(i)) then
            r%conditional_second_moment(i) = nan()
         else
            r%conditional_second_moment(i) = r%second_moment_numerator(i)/r%marginal(i)
         end if
      end do
      r%invalid_moment_mask = r%low_density_mask .or. .not. is_finite(r%conditional_second_moment)
      where (.not. r%invalid_moment_mask) r%invalid_moment_mask = r%conditional_second_moment <= 0.0_dp
      r%density_floor = config%density_floor
   end function project_conditional_variance

   !> Markovian projection, explicit extrapolation, caps and damping for one slice
   function recover_leverage_slice(target, moments, previous, config, volatility_scale) result(u)
      real(dp), intent(in) :: target(:), previous(:)
      type(conditional_moment_result_t), intent(in) :: moments
      type(lsv_projection_config_t), intent(in) :: config
      real(dp), intent(in), optional :: volatility_scale
      type(leverage_update_result_t) :: u
      real(dp), allocatable :: proposed(:)
      integer, allocatable :: valid(:)
      real(dp) :: scale
      integer :: n, i
      n = size(moments%marginal)
      if (.not. density_mass_ok(moments%total_mass, moments%negative_density_mass, config%mass_tolerance, &
                                config%negative_mass_tolerance)) error stop 'LSV projection: density check failed'
      if (moments%density_floor /= config%density_floor) &
         error stop 'use the same density floor for projection and leverage recovery'
      if (size(target) /= n .or. any(target <= 0.0_dp) .or. .not. all(is_finite(target))) &
         error stop 'target_local_volatility must be a positive finite vector'
      if (size(previous) /= n .or. any(previous < config%leverage_floor) .or. any(previous > config%leverage_cap)) &
         error stop 'previous_leverage must lie within configured bounds'
      scale = 1.0_dp
      if (present(volatility_scale)) scale = volatility_scale
      if (.not. is_finite(scale) .or. scale <= 0.0_dp) error stop 'volatility_scale must be finite and positive'
      allocate (u%raw_leverage(n))
      u%raw_leverage = nan()
      where (.not. moments%invalid_moment_mask) u%raw_leverage = target/(scale*sqrt(moments%conditional_second_moment))
      if (any(moments%invalid_moment_mask) .and. config%low_density_policy == LOW_DENSITY_RAISE) &
         error stop 'conditional moment is invalid at one or more x nodes'
      u%effective_second_moment = moments%conditional_second_moment
      if (any(moments%invalid_moment_mask)) then
         valid = pack([(i, i = 1, n)], .not. moments%invalid_moment_mask)
         if (size(valid) == 0) error stop 'conditional moment is invalid at every x node'
         do i = 1, n
            if (moments%invalid_moment_mask(i)) u%effective_second_moment(i) = &
               interp1(real(i - 1, dp), real(valid - 1, dp), moments%conditional_second_moment(valid))
         end do
      end if
      proposed = target/(scale*sqrt(u%effective_second_moment))
      u%capped_mask = proposed < config%leverage_floor .or. proposed > config%leverage_cap
      u%bounded_leverage = min(max(proposed, config%leverage_floor), config%leverage_cap)
      u%accepted_leverage = (1.0_dp - config%damping)*previous + config%damping*u%bounded_leverage
      u%accepted_leverage = min(max(u%accepted_leverage, config%leverage_floor), config%leverage_cap)
      u%extrapolated_mask = moments%invalid_moment_mask
      u%damping = config%damping
      u%volatility_scale = scale
   end function recover_leverage_slice

   !> bind the numerical settings and construct the initial point mass and leverage
   subroutine new_run(run, grid, config, adi, params, target, steps, leverage_times, quote_chain)
      type(projection_run_t), intent(out) :: run
      type(tensor_grid2d_t), intent(in) :: grid
      type(lsv_projection_config_t), intent(in) :: config
      type(adi_config_t), intent(in) :: adi
      type(logsv_params_t), intent(in) :: params
      type(local_vol_surface_t), intent(in) :: target
      integer, intent(in), optional :: steps(:)
      real(dp), intent(in), optional :: leverage_times(:)
      type(option_chain_t), intent(in), optional :: quote_chain
      real(dp), allocatable :: knots(:), first_target(:), times(:)
      type(vec_t), allocatable :: k(:)
      type(cvec_t), allocatable :: t(:)
      real(dp) :: sigma0
      integer :: i, n
      if (target%coordinate /= COORD_LOG_FORWARD) error stop 'a log-forward LocalVolSurface is required'
      times = target%times
      n = size(times)
      if (times(1) <= 0.0_dp) error stop 'the first target maturity must be positive'
      if (present(steps)) then
         run%target_counts = steps_from(steps, n)
      else
         run%target_counts = steps_from([DEFAULT_LSV_STEPS], n)
      end if
      run%model = new_lsv_model(params)
      run%adi = adi
      run%times = times
      if (present(leverage_times)) then
         if (any(leverage_times <= 0.0_dp) .or. any(leverage_times > times(n))) &
            error stop 'leverage_times must increase within (0, last target expiry]'
         run%times = union_sorted(times, leverage_times)
      end if
      if (present(leverage_times) .or. config%collocation == COLLOCATION_MIDPOINT) then
         knots = run%model%time_knots()
         run%times = union_sorted(run%times, pack(knots, knots > 0.0_dp .and. knots < times(n)))
      end if
      allocate (run%counts(size(run%times)))
      do i = 1, size(run%times)
         run%counts(i) = run%target_counts(min(searchsorted_left(times, run%times(i)), n))
      end do
      if (present(quote_chain)) then
         run%quotes = quote_chain
      else
         allocate (k(n), t(n))
         do i = 1, n
            k(i)%v = [1.0_dp]
            t(i)%v = ['C ']
         end do
         run%quotes = new_option_chain(times, [(1.0_dp, i = 1, n)], k, t, discfactors=[(1.0_dp, i = 1, n)])
      end if
      do i = 1, size(run%quotes%ttms)
         if (any(run%quotes%optiontypes_ttms(i)%v /= 'C' .and. run%quotes%optiontypes_ttms(i)%v /= 'P')) &
            error stop 'quote_chain must contain ordinary European calls and puts'
      end do
      sigma0 = run%model%params%sigma0
      if (.not. (grid%x%nodes(1) < 0.0_dp .and. 0.0_dp < grid%x%nodes(grid%nx()) .and. 0.0_dp <= grid%y%nodes(1) &
                 .and. grid%y%nodes(1) < sigma0 .and. sigma0 < grid%y%nodes(grid%ny()))) &
         error stop 'initial (0, sigma0) must be interior, with nonnegative volatility'
      run%initial_density = grid%project_delta(0.0_dp, sigma0)
      first_target = target%evaluate(times(1), grid%x%nodes)
      run%initial_leverage = min(max(first_target/(run%model%volatility_scale(run%times(1))*sigma0), &
                                     config%leverage_floor), config%leverage_cap)
      run%solver%config = adi
      run%solver%density_policy%negativity_tolerance = config%negative_mass_tolerance
      run%solver%density_policy%mass_error_tolerance = config%mass_tolerance
      run%grid = grid
      run%config = config
      run%target = target
   contains
      function steps_from(s, m) result(c)
         integer, intent(in) :: s(:), m
         integer, allocatable :: c(:)
         integer :: j
         if (size(s) == 1) then
            c = [(s(1), j = 1, m)]
         else
            if (size(s) /= m) error stop 'steps_per_interval must have one count per target expiry'
            c = s
         end if
         if (any(c < 1)) error stop 'steps_per_interval must contain positive integers'
      end function steps_from
   end subroutine new_run

   !> propagate one candidate leverage row from (start_time, start) to end
   subroutine run_advance(run, start_time, start, end, steps, candidate, time, values, diagnostics, row)
      type(projection_run_t), intent(in) :: run
      real(dp), intent(in) :: start_time, start(:, :), end, candidate(:)
      integer, intent(in) :: steps
      real(dp), intent(out) :: time
      real(dp), allocatable, intent(out) :: values(:, :), row(:)
      type(pde_diagnostics_2d_t), allocatable, intent(out) :: diagnostics(:)
      type(lsv_model_t) :: applied
      applied = run%model
      applied%has_surface = .true.
      applied%surface = new_leverage_surface([end], run%grid%x, reshape(candidate, [1, size(candidate)]), &
                                             run%config%leverage_floor, run%config%leverage_cap)
      time = start_time
      values = start
      allocate (diagnostics(0))
      call lsv_advance(applied, run%grid, run%solver, time, values, end, steps, run%config%quadratic_start, diagnostics)
      row = applied%surface%values(1, :)
   end subroutine run_advance

   !> project one propagated candidate from the interval-start density
   function run_evaluate(run, start_time, start, maturity, steps_in, candidate) result(sl)
      type(projection_run_t), intent(in) :: run
      real(dp), intent(in) :: start_time, start(:, :), maturity, candidate(:)
      integer, intent(in) :: steps_in
      type(lsv_projection_slice_t) :: sl
      real(dp) :: sample_time, middle
      integer :: steps
      sample_time = maturity
      steps = steps_in
      if (run%config%collocation == COLLOCATION_MIDPOINT) then
         middle = start_time + 0.5_dp*(maturity - start_time)
         if (start_time < middle .and. middle < maturity) then
            sample_time = middle
            steps = (steps + 1)/2
         end if
      end if
      call run_advance(run, start_time, start, sample_time, steps, candidate, sl%terminal_time, sl%terminal_density, &
                       sl%diagnostics, sl%propagation_leverage)
      sl%conditional_moments = project_conditional_variance(run%grid, sl%terminal_density, run%config)
      sl%leverage_update = recover_leverage_slice(run%target%evaluate(sample_time, run%grid%x%nodes), &
                                                  sl%conditional_moments, candidate, run%config, &
                                                  run%model%volatility_scale(sample_time))
      allocate (sl%collocation_diagnostics(0))
   end function run_evaluate

   !> carry the accepted midpoint row over the full interval from its original start
   subroutine run_finish(run, trial, start_time, start, maturity, steps, row)
      type(projection_run_t), intent(in) :: run
      type(lsv_projection_slice_t), intent(inout) :: trial
      real(dp), intent(in) :: start_time, start(:, :), maturity, row(:)
      integer, intent(in) :: steps
      type(pde_diagnostics_2d_t), allocatable :: diagnostics(:)
      real(dp), allocatable :: values(:, :), applied(:)
      real(dp) :: time
      integer :: last
      if (trial%terminal_time == maturity) return
      call run_advance(run, start_time, start, maturity, steps, row, time, values, diagnostics, applied)
      last = size(diagnostics)
      if (.not. density_mass_ok(diagnostics(last)%mass, diagnostics(last)%negative_mass, run%config%mass_tolerance, &
                                run%config%negative_mass_tolerance)) error stop 'LSV accepted-row propagation failed its density check'
      trial%collocation_diagnostics = trial%diagnostics
      trial%collocation_leverage = trial%propagation_leverage
      trial%propagation_leverage = applied
      trial%terminal_time = time
      trial%terminal_density = values
      trial%diagnostics = diagnostics
   end subroutine run_finish

   !> bind the chosen leverage rows to the snapshotted dynamics
   function run_fitted_model(run, rows) result(m)
      type(projection_run_t), intent(in) :: run
      real(dp), intent(in) :: rows(:, :)
      type(lsv_model_t) :: m
      m = run%model
      m%has_surface = .true.
      m%surface = new_leverage_surface(run%times, run%grid%x, rows, run%config%leverage_floor, run%config%leverage_cap)
   end function run_fitted_model

   !> restart the fitted law at zero and value it and the local-vol target at the quotes
   function run_reprice(run, model) result(rows)
      type(projection_run_t), intent(in) :: run
      type(lsv_model_t), intent(in) :: model
      type(lsv_repricing_slice_t), allocatable :: rows(:)
      type(option_chain_t) :: replay
      type(logsv_pde_pricer_t) :: pricer
      type(logsv_pde_result_t) :: fitted
      type(local_vol_pde_pricer_t) :: lv
      type(local_vol_pde_result_t) :: reference
      type(vec_t), allocatable :: k(:)
      type(cvec_t), allocatable :: ty(:)
      real(dp), allocatable :: times(:), changes(:), ends(:), fwd(:), df(:), vols(:), prices(:), ev(:)
      integer, allocatable :: quoted(:), indices(:)
      real(dp) :: t, variance
      logical :: flat
      integer :: i, j, n, m, b
      times = run%target%times
      n = size(times)
      allocate (changes(0))
      do i = 1, n - 1
         if (run%target_counts(i + 1) /= run%target_counts(i)) changes = [changes, times(i)]
      end do
      associate (chain => run%quotes)
         ends = union_sorted(chain%ttms, pack(changes, changes < chain%ttms(size(chain%ttms))))
         allocate (quoted(size(chain%ttms)))
         do i = 1, size(chain%ttms)
            quoted(i) = searchsorted_left(ends, chain%ttms(i))
         end do
         if (size(ends) == size(chain%ttms)) then
            replay = chain
         else
            m = size(ends)
            allocate (k(m), ty(m))
            fwd = [(1.0_dp, i = 1, m)]
            df = [(1.0_dp, i = 1, m)]
            do i = 1, m
               k(i)%v = [1.0_dp]
               ty(i)%v = ['C ']
            end do
            do i = 1, size(quoted)
               fwd(quoted(i)) = chain%forwards(i)
               df(quoted(i)) = chain%discfactors(i)
               k(quoted(i))%v = chain%strikes_ttms(i)%v
               ty(quoted(i))%v = chain%optiontypes_ttms(i)%v
            end do
            replay = new_option_chain(ends, fwd, k, ty, discfactors=df)
         end if
         allocate (indices(size(replay%ttms)))
         do i = 1, size(replay%ttms)
            indices(i) = min(searchsorted_left(times, replay%ttms(i)), n)
         end do
         pricer%grid = run%grid
         pricer%has_grid = .true.
         pricer%steps_per_interval = run%target_counts(indices)
         pricer%adi = run%adi
         pricer%quadratic_start = run%config%quadratic_start
         fitted = pricer%price_chain_detailed(replay, model)
         flat = all(run%target%values == spread(run%target%values(:, 1), 2, size(run%target%values, 2)))
         if (.not. flat) then
            lv%steps_per_interval = max(128, maxval(run%target_counts))
            reference = lv%price_chain_detailed(chain, run%target)
         end if
         allocate (rows(size(chain%ttms)))
         do i = 1, size(chain%ttms)
            t = chain%ttms(i)
            if (flat) then
               ev = [pack(times, times < t), t]
               variance = 0.0_dp
               do j = 1, size(ev)
                  b = min(searchsorted_left(times, ev(j)), n)
                  if (j == 1) then
                     variance = variance + ev(1)*run%target%values(b, 1)**2
                  else
                     variance = variance + (ev(j) - ev(j - 1))*run%target%values(b, 1)**2
                  end if
               end do
               vols = [(sqrt(variance/t), j = 1, size(chain%strikes_ttms(i)%v))]
               prices = bsm_slice_prices(t, chain%forwards(i), chain%strikes_ttms(i)%v, vols, &
                                         chain%optiontypes_ttms(i)%v, chain%discfactors(i))
            else
               prices = reference%prices(i)%v
               vols = reference%implied_vols(i)%v
            end if
            rows(i)%ttm = t
            rows(i)%forward = chain%forwards(i)
            rows(i)%discount_factor = chain%discfactors(i)
            rows(i)%strikes = chain%strikes_ttms(i)%v
            rows(i)%option_types = chain%optiontypes_ttms(i)%v
            rows(i)%model_prices = fitted%prices(quoted(i))%v
            rows(i)%target_prices = prices
            rows(i)%model_ivols = fitted%implied_vols(quoted(i))%v
            rows(i)%target_ivols = vols
            rows(i)%density_mass = fitted%expiries(quoted(i))%mass
            rows(i)%negative_mass = fitted%expiries(quoted(i))%negative_mass
         end do
      end associate
   end function run_reprice

   !> SequentialLSVProjector.project: one conditional-moment update per calendar bucket
   function projector_project(self, params, target, steps_per_interval, leverage_times, quote_chain) result(res)
      class(lsv_projector_t), intent(in) :: self
      type(logsv_params_t), intent(in) :: params
      type(local_vol_surface_t), intent(in) :: target
      integer, intent(in), optional :: steps_per_interval(:)
      real(dp), intent(in), optional :: leverage_times(:)
      type(option_chain_t), intent(in), optional :: quote_chain
      type(lsv_projection_result_t) :: res
      type(projection_run_t) :: run
      real(dp), allocatable :: state(:, :), previous(:), rows(:, :)
      real(dp) :: time
      integer :: i
      call new_run(run, self%grid, self%config, self%adi, params, target, steps_per_interval, leverage_times, quote_chain)
      state = run%initial_density
      time = 0.0_dp
      previous = run%initial_leverage
      allocate (res%slices(size(run%times)), rows(size(run%times), self%grid%nx()))
      do i = 1, size(run%times)
         res%slices(i) = run_evaluate(run, time, state, run%times(i), run%counts(i), previous)
         call run_finish(run, res%slices(i), time, state, run%times(i), run%counts(i), &
                         res%slices(i)%leverage_update%accepted_leverage)
         state = res%slices(i)%terminal_density
         time = res%slices(i)%terminal_time
         previous = res%slices(i)%leverage_update%accepted_leverage
         rows(i, :) = previous
      end do
      res%model = run_fitted_model(run, rows)
      res%repricing = run_reprice(run, res%model)
   end function projector_project

   !> LSVFixedPointCalibrator.calibrate: iterate the projection per bucket from its start law
   function fixed_point_calibrate(self, params, target, steps_per_interval, leverage_times, quote_chain) result(res)
      class(lsv_fixed_point_calibrator_t), intent(in) :: self
      type(logsv_params_t), intent(in) :: params
      type(local_vol_surface_t), intent(in) :: target
      integer, intent(in), optional :: steps_per_interval(:)
      real(dp), intent(in), optional :: leverage_times(:)
      type(option_chain_t), intent(in), optional :: quote_chain
      type(lsv_fixed_point_result_t) :: res
      type(projection_run_t) :: run
      type(lsv_projection_slice_t) :: trial
      type(lsv_fixed_point_iteration_t), allocatable :: history(:)
      real(dp), allocatable :: state(:, :), candidate(:), change(:), scale(:), rows(:, :)
      real(dp) :: time
      logical :: converged
      integer :: i, number
      character(len=160) :: buf
      if (self%config%maximum_iterations < 1) error stop 'maximum_iterations must be a positive integer'
      call new_run(run, self%grid, self%config%lsv_projection_config_t, self%adi, params, target, steps_per_interval, &
                   leverage_times, quote_chain)
      state = run%initial_density
      time = 0.0_dp
      candidate = run%initial_leverage
      allocate (res%slices(size(run%times)), rows(size(run%times), self%grid%nx()))
      do i = 1, size(run%times)
         allocate (history(0))
         converged = .false.
         do number = 1, self%config%maximum_iterations
            trial = run_evaluate(run, time, state, run%times(i), run%counts(i), candidate)
            change = abs(trial%leverage_update%bounded_leverage - candidate)
            scale = max(abs(candidate), abs(trial%leverage_update%bounded_leverage))
            converged = all(change <= self%config%absolute_tolerance + self%config%relative_tolerance*scale)
            if (converged) call run_finish(run, trial, time, state, run%times(i), run%counts(i), candidate)
            history = [history, lsv_fixed_point_iteration_t(trial, maxval(change), maxval(change/scale), converged)]
            if (converged) exit
            candidate = trial%leverage_update%accepted_leverage
         end do
         if (.not. converged) then
            write (buf, '(a,g0,a,g0,a,i0,a,es12.5,a)') 'LSV fixed point failed to converge on [', time, ', ', &
               run%times(i), '] after ', size(history), ' iterations (maximum absolute residual ', &
               history(size(history))%maximum_absolute_residual, ')'
            write (*, '(a)') trim(buf)
            error stop 'LSV fixed point failed to converge'
         end if
         res%slices(i)%start_time = time
         res%slices(i)%start_density = state
         call move_alloc(history, res%slices(i)%iterations)
         state = trial%terminal_density
         time = trial%terminal_time
         candidate = trial%propagation_leverage
         rows(i, :) = trial%propagation_leverage
      end do
      res%model = run_fitted_model(run, rows)
      res%repricing = run_reprice(run, res%model)
   end function fixed_point_calibrate

   ! ---------------------------------------------------------------- parametric calibration

   !> ImpliedVolCalibrationTarget with its Black call prices
   function new_implied_vol_target(times, strikes, implied_volatilities, forward, discount_factor) result(t)
      real(dp), intent(in) :: times(:), strikes(:), implied_volatilities(:, :)
      real(dp), intent(in), optional :: forward, discount_factor
      type(implied_vol_target_t) :: t
      character(len=2), allocatable :: types(:)
      integer :: i
      if (size(times) == 0 .or. any(times <= 0.0_dp)) error stop 'target times must be positive and strictly increasing'
      if (size(times) > 1) then
         if (any(times(2:) - times(:size(times) - 1) <= 0.0_dp)) error stop 'target times must be positive and strictly increasing'
      end if
      if (size(strikes) < 2 .or. any(strikes <= 0.0_dp) .or. any(strikes(2:) - strikes(:size(strikes) - 1) <= 0.0_dp)) &
         error stop 'target strikes must be positive and strictly increasing'
      if (size(implied_volatilities, 1) /= size(times) .or. size(implied_volatilities, 2) /= size(strikes) .or. &
          any(implied_volatilities <= 0.0_dp)) error stop 'implied_volatilities must be positive with shape (n_times, n_strikes)'
      t%times = times
      t%strikes = strikes
      t%implied_volatilities = implied_volatilities
      if (present(forward)) t%forward = forward
      if (present(discount_factor)) t%discount_factor = discount_factor
      if (.not. is_finite(t%forward) .or. t%forward <= 0.0_dp) error stop 'forward must be finite and positive'
      if (.not. is_finite(t%discount_factor) .or. t%discount_factor <= 0.0_dp) error stop 'discount_factor must be finite and positive'
      allocate (types(size(strikes)), t%target_calls(size(times), size(strikes)))
      types = 'C'
      do i = 1, size(times)
         t%target_calls(i, :) = bsm_slice_prices(times(i), t%forward, strikes, implied_volatilities(i, :), types, &
                                                 t%discount_factor)
      end do
   end function new_implied_vol_target

   !> positive unit-sum calibration weights under a weighting convention
   function calibration_weights(weighting, maturity, forward, strikes, implied_volatilities) result(w)
      integer, intent(in) :: weighting
      real(dp), intent(in) :: maturity, forward, strikes(:), implied_volatilities(:)
      real(dp), allocatable :: w(:), m(:)
      integer :: i_
      if (maturity <= 0.0_dp .or. forward <= 0.0_dp) error stop 'maturity and forward must be finite and positive'
      select case (weighting)
      case (WEIGHTING_UNIFORM)
         w = [(1.0_dp, i_ = 1, size(strikes))]
      case (WEIGHTING_VEGA_NORMALIZED)
         w = bsm_slice_vegas(maturity, forward, strikes, implied_volatilities)
      case default
         m = strikes/forward - 1.0_dp
         w = exp(-(m*m)/maturity)
         w(minloc(abs(strikes - forward), 1)) = 100.0_dp*w(minloc(abs(strikes - forward), 1))
      end select
      if (.not. all(is_finite(w)) .or. any(w <= 0.0_dp)) error stop 'calibration weights must be finite and positive'
      w = w/sum(w)
   end function calibration_weights

   !> lower (1, :) and upper (2, :) parameter bounds of a family
   function parametric_bounds(family) result(b)
      integer, intent(in) :: family
      real(dp), allocatable :: b(:, :)
      select case (family)
      case (LV_FLAT)
         b = reshape([0.01_dp, 5.0_dp], [2, 1])
      case (LV_SKEW)
         b = reshape([0.01_dp, 5.0_dp, -50.0_dp, 50.0_dp], [2, 2])
      case (LV_SMILE)
         b = reshape([0.01_dp, 5.0_dp, 0.01_dp, 30.0_dp], [2, 2])
      case (LV_PRODUCT)
         b = reshape([0.01_dp, 5.0_dp, -50.0_dp, 50.0_dp, 0.01_dp, 30.0_dp], [2, 3])
      case default
         b = reshape([0.01_dp, 5.0_dp, -10.0_dp, 10.0_dp, 0.01_dp, 20.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [2, 5])
      end select
   end function parametric_bounds

   !> least-squares polynomial of degree deg (numpy.polyfit order: highest power first)
   function polyfit(x, y, deg) result(c)
      real(dp), intent(in) :: x(:), y(:)
      integer, intent(in) :: deg
      real(dp) :: c(deg + 1), a(size(x), deg + 1), ata(deg + 1, deg + 1), aty(deg + 1), row(deg + 1), t
      integer :: j, k, p, i, n
      do j = 0, deg
         a(:, j + 1) = x**(deg - j)
      end do
      ata = matmul(transpose(a), a)
      aty = matmul(transpose(a), y)
      n = deg + 1
      do k = 1, n
         p = k - 1 + maxloc(abs(ata(k:n, k)), 1)
         if (p /= k) then
            row = ata(k, :); ata(k, :) = ata(p, :); ata(p, :) = row
            t = aty(k); aty(k) = aty(p); aty(p) = t
         end if
         do i = k + 1, n
            t = ata(i, k)/ata(k, k)
            ata(i, k:n) = ata(i, k:n) - t*ata(k, k:n)
            aty(i) = aty(i) - t*aty(k)
         end do
      end do
      do i = n, 1, -1
         c(i) = (aty(i) - sum(ata(i, i + 1:n)*c(i + 1:n)))/ata(i, i)
      end do
   end function polyfit

   !> start matching the local-volatility level and derivatives near log-forward zero
   function prefit_start(cfg, x, local_vol) result(p)
      type(lsv_parametric_config_t), intent(in) :: cfg
      real(dp), intent(in) :: x(:), local_vol(:)
      real(dp), allocatable :: p(:), poly(:)
      real(dp) :: atm, skew, curvature, smile, scale
      atm = interp1(0.0_dp, x, local_vol)
      poly = polyfit(x, local_vol, min(2, size(x) - 1))
      skew = poly(size(poly) - 1)
      curvature = 0.0_dp
      if (size(poly) == 3) curvature = 2.0_dp*poly(1)
      smile = sqrt(max(curvature/atm, 0.0_dp))
      scale = 2.0_dp*atm/(1.0_dp + cfg%formula_weight)
      select case (cfg%family)
      case (LV_FLAT)
         p = [atm]
      case (LV_SKEW)
         p = [scale, 1.0_dp + skew/atm]
      case (LV_SMILE)
         p = [atm, smile]
      case (LV_PRODUCT)
         p = [scale, 1.0_dp + skew/atm, smile]
      case default
         p = [atm, skew, 0.5_dp*curvature, 0.0_dp, 0.0_dp]
      end select
   end function prefit_start

   function prefit_residual(self, x) result(r)
      class(prefit_residual_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: r(:)
      type(parametric_local_vol_t) :: f
      f = new_parametric_local_vol(self%cfg%family, x, self%cfg%formula_weight)
      r = self%w*(f%raw_evaluate(self%x) - self%local_vol)
   end function prefit_residual

   !> evaluate one trial; ok is false for an inadmissible trial (reason in msg)
   subroutine evaluate_trial(self, parameters, ev, ok, msg)
      class(slice_residual_t), intent(inout) :: self
      real(dp), intent(in) :: parameters(:)
      type(lsv_calibration_evaluation_t), intent(out) :: ev
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(parametric_local_vol_t) :: f
      type(lsv_model_t) :: applied
      type(pde_diagnostics_2d_t), allocatable :: diagnostics(:)
      real(dp), allocatable :: raw(:), leverage(:), marginal(:), calls(:), ivs(:), values(:, :)
      real(dp) :: time, mass, negative
      integer :: k
      ok = .false.
      f = new_parametric_local_vol(self%cfg%family, parameters, self%cfg%formula_weight)
      raw = f%raw_evaluate(self%grid%x%nodes)
      if (.not. all(is_finite(raw)) .or. any(raw <= 0.0_dp)) then
         msg = 'parametric local volatility must remain finite and strictly positive'
         return
      end if
      leverage = min(max(raw, self%cfg%leverage_floor), self%cfg%leverage_cap)
      applied = self%model
      applied%has_surface = .true.
      applied%surface = new_leverage_surface([self%end], self%grid%x, reshape(leverage, [1, size(leverage)]), &
                                             self%cfg%leverage_floor, self%cfg%leverage_cap)
      self%replays = self%replays + 1
      time = self%start_time
      values = self%start_density
      allocate (diagnostics(0))
      call lsv_advance(applied, self%grid, self%solver, time, values, self%end, self%steps, self%cfg%quadratic_start, &
                       diagnostics)
      mass = self%grid%integrate(values)
      negative = -self%grid%integrate(min(values, 0.0_dp))
      self%peak_negative_mass = max(self%peak_negative_mass, negative)
      self%peak_step_negative_mass = max(self%peak_step_negative_mass, maxval(diagnostics%negative_mass))
      if (.not. density_mass_ok(mass, negative, self%cfg%mass_tolerance, self%cfg%negative_mass_tolerance, msg)) return
      if (.not. all(is_finite(values))) then
         msg = 'non-finite terminal density'
         return
      end if
      marginal = self%grid%x%weights*self%grid%marginalize_y(values)
      calls = self%discount*matmul(self%payoffs, marginal)
      allocate (ivs(size(calls)))
      do k = 1, size(calls)
         ivs(k) = bsm_implied_vol(self%forward, self%strikes(k), self%end, calls(k), 'C', self%discount)
         if (ivs(k) > 5.0_dp) ivs(k) = nan()
      end do
      if (.not. all(is_finite(ivs))) then
         msg = 'Black IV inversion failed'
         return
      end if
      ev%parameters = parameters
      ev%leverage_values = applied%surface%values(1, :)
      ev%model_calls = calls
      ev%model_implied_volatilities = ivs
      ev%weighted_residuals = self%sqrt_weights*(ivs - self%market_iv)
      ev%terminal_time = time
      ev%terminal_density = values
      ev%negative_mass = negative
      ok = .true.
      msg = ''
   end subroutine evaluate_trial

   function slice_residual(self, x) result(r)
      class(slice_residual_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: r(:)
      type(lsv_calibration_evaluation_t) :: ev
      character(len=:), allocatable :: msg
      logical :: ok
      integer :: i_
      call evaluate_trial(self, x, ev, ok, msg)
      if (.not. ok) then
         self%rejected = self%rejected + 1
         self%last_reason = msg
         r = [(self%penalty, i_ = 1, size(self%market_iv))]
         return
      end if
      self%admissible = .true.
      r = ev%weighted_residuals
   end function slice_residual

   !> LSVParametricCalibrator.calibrate: prefit local volatility, minimize weighted Black IV
   !> errors per expiry and replay each fit; initial_parameters(expiry, parameter) optional
   function parametric_calibrate(self, params, target, prefit_local_volatility, steps_per_interval, &
                                 initial_parameters) result(res)
      class(lsv_parametric_calibrator_t), intent(in) :: self
      type(logsv_params_t), intent(in) :: params
      type(implied_vol_target_t), intent(in) :: target
      type(local_vol_surface_t), intent(in) :: prefit_local_volatility
      integer, intent(in), optional :: steps_per_interval(:)
      real(dp), intent(in), optional :: initial_parameters(:, :)
      type(lsv_parametric_result_t) :: res
      type(lsv_model_t) :: model
      type(pde2d_adi_solver_t) :: solver
      real(dp), allocatable :: bounds(:, :), x(:), spots(:), payoffs(:, :), state(:, :), rows(:, :)
      integer, allocatable :: counts(:)
      real(dp) :: sigma0, time
      integer :: i, k, np
      associate (cfg => self%config, g => self%grid)
         if (g%y%nodes(1) < 0.0_dp) error stop 'a tensor grid with nonnegative volatility nodes is required'
         if (prefit_local_volatility%coordinate /= COORD_LOG_FORWARD .or. size(prefit_local_volatility%times) /= &
             size(target%times)) error stop 'prefit requires a log-forward local volatility surface at target times'
         if (any(prefit_local_volatility%times /= target%times)) &
            error stop 'prefit requires a log-forward local volatility surface at target times'
         bounds = parametric_bounds(cfg%family)
         np = size(bounds, 2)
         if (size(target%strikes) < np) error stop 'too few strikes to identify the selected family'
         if (present(initial_parameters)) then
            if (size(initial_parameters, 1) /= size(target%times) .or. size(initial_parameters, 2) /= np) &
               error stop 'initial_parameters must have one bounded parameter row per expiry'
            do k = 1, np
               if (any(initial_parameters(:, k) < bounds(1, k)) .or. any(initial_parameters(:, k) > bounds(2, k))) &
                  error stop 'initial_parameters must have one bounded parameter row per expiry'
            end do
         end if
         model = new_lsv_model(params)
         sigma0 = model%params%sigma0
         if (.not. (g%x%nodes(1) < 0.0_dp .and. 0.0_dp < g%x%nodes(g%nx()) .and. g%y%nodes(1) < sigma0 .and. &
                    sigma0 < g%y%nodes(g%ny()))) error stop 'initial (0, sigma0) must be interior to the calibration grid'
         if (present(steps_per_interval)) then
            if (size(steps_per_interval) == 1) then
               counts = [(steps_per_interval(1), i = 1, size(target%times))]
            else
               counts = steps_per_interval
            end if
         else
            counts = [(DEFAULT_LSV_STEPS, i = 1, size(target%times))]
         end if
         if (size(counts) /= size(target%times) .or. any(counts < 1)) error stop 'steps_per_interval must contain positive integers'
         state = g%project_delta(0.0_dp, sigma0)
         time = 0.0_dp
         x = log(target%strikes/target%forward)
         spots = target%forward*exp(g%x%nodes)
         allocate (payoffs(size(target%strikes), g%nx()))
         do k = 1, size(target%strikes)
            payoffs(k, :) = max(spots - target%strikes(k), 0.0_dp)
         end do
         solver%config = self%adi
         allocate (res%slices(size(target%times)), rows(size(target%times), g%nx()))
         do i = 1, size(target%times)
            if (present(initial_parameters)) then
               res%slices(i) = fit_slice(self, model, solver, time, state, target, i, counts(i), payoffs, x, &
                                         prefit_local_volatility%evaluate(target%times(i), x), bounds, initial_parameters(i, :))
            else
               res%slices(i) = fit_slice(self, model, solver, time, state, target, i, counts(i), payoffs, x, &
                                         prefit_local_volatility%evaluate(target%times(i), x), bounds)
            end if
            state = res%slices(i)%final_evaluation%terminal_density
            time = res%slices(i)%final_evaluation%terminal_time
            rows(i, :) = res%slices(i)%final_evaluation%leverage_values
         end do
         res%model = model
         res%model%has_surface = .true.
         res%model%surface = new_leverage_surface(target%times, g%x, rows, cfg%leverage_floor, cfg%leverage_cap)
      end associate
   end function parametric_calibrate

   !> one expiry: prefit, least squares with fallback starts, admissible final replay
   function fit_slice(self, model, solver, start_time, state, target, index, steps, payoffs, x, local_vol, bounds, &
                      supplied_start) result(sl)
      class(lsv_parametric_calibrator_t), intent(in) :: self
      type(lsv_model_t), intent(in) :: model
      type(pde2d_adi_solver_t), intent(in) :: solver
      real(dp), intent(in) :: start_time, state(:, :), payoffs(:, :), x(:), local_vol(:), bounds(:, :)
      type(implied_vol_target_t), intent(in) :: target
      integer, intent(in) :: index, steps
      real(dp), intent(in), optional :: supplied_start(:)
      type(lsv_parametric_slice_t) :: sl
      type(prefit_residual_t) :: pre
      type(slice_residual_t) :: fn
      type(least_squares_result_t) :: prefit, opt
      type(parametric_local_vol_t) :: f
      real(dp), allocatable :: weights(:), initial(:), pstart(:), neutral(:), trial_starts(:, :), check(:)
      character(len=:), allocatable :: msg
      real(dp) :: end
      integer :: evaluations, s, nstarts
      logical :: ok
      associate (cfg => self%config)
         end = target%times(index)
         weights = calibration_weights(cfg%weighting, end, target%forward, target%strikes, &
                                       target%implied_volatilities(index, :))
         pre%cfg = cfg
         pre%x = x
         pre%local_vol = local_vol
         pre%w = sqrt(weights/sum(weights))
         prefit = least_squares(pre, min(max(prefit_start(cfg, x, local_vol), bounds(1, :)), bounds(2, :)), bounds(1, :), &
                                bounds(2, :), cfg%optimizer_ftol, cfg%optimizer_xtol, cfg%optimizer_gtol, &
                                cfg%prefit_maximum_evaluations)
         if (.not. prefit%success) error stop 'LSV calibration: local-volatility prefit failed'
         f = new_parametric_local_vol(cfg%family, prefit%x, cfg%formula_weight)
         check = f%evaluate(x)
         pstart = prefit%x
         if (cfg%family == LV_WING) then
            pstart = pstart/(model%volatility_scale(end)*model%params%sigma0)
         else
            pstart(1) = pstart(1)/(model%volatility_scale(end)*model%params%sigma0)
         end if
         pstart = min(max(pstart, bounds(1, :)), bounds(2, :))
         if (present(supplied_start)) then
            initial = supplied_start
         else
            initial = pstart
         end if
         neutral = min(max(prefit_start(cfg, x, [(1.0_dp, s = 1, size(x))]), bounds(1, :)), bounds(2, :))
         allocate (trial_starts(size(initial), 3))
         nstarts = 1
         trial_starts(:, 1) = initial
         if (any(initial /= pstart)) then
            nstarts = nstarts + 1
            trial_starts(:, nstarts) = pstart
         end if
         if (any(neutral /= initial) .and. any(neutral /= pstart)) then
            nstarts = nstarts + 1
            trial_starts(:, nstarts) = neutral
         end if
         fn%cfg = cfg
         fn%grid = self%grid
         fn%model = model
         fn%solver = solver
         fn%start_time = start_time
         fn%start_density = state
         fn%end = end
         fn%steps = steps
         fn%payoffs = payoffs
         fn%strikes = target%strikes
         fn%forward = target%forward
         fn%discount = target%discount_factor
         fn%market_iv = target%implied_volatilities(index, :)
         fn%sqrt_weights = sqrt(weights)
         fn%penalty = max(5.0_dp, maxval(fn%market_iv))
         evaluations = 0
         do s = 1, nstarts
            opt = least_squares(fn, trial_starts(:, s), bounds(1, :), bounds(2, :), cfg%optimizer_ftol, cfg%optimizer_xtol, &
                                cfg%optimizer_gtol, cfg%maximum_evaluations - evaluations)
            evaluations = evaluations + opt%nfev
            if (fn%admissible .or. evaluations >= cfg%maximum_evaluations) exit
         end do
         if (.not. fn%admissible) then
            write (*, '(a)') 'LSV calibration: no admissible leverage trial: '//fn%last_reason
            error stop 'LSV calibration: no admissible leverage trial'
         end if
         if (.not. opt%success) then
            write (*, '(a,i0,a)') 'LSV calibration: leverage optimizer failed after ', evaluations, ' evaluations: '// &
               opt%message
            error stop 'LSV calibration: leverage optimizer failed'
         end if
         call evaluate_trial(fn, opt%x, sl%final_evaluation, ok, msg)
         if (.not. ok) then
            write (*, '(a)') 'LSV calibration: inadmissible final replay: '//msg
            error stop 'LSV calibration: inadmissible final replay'
         end if
         sl%prefit_parameters = prefit%x
         sl%initial_parameters = initial
         sl%weights = weights
         sl%optimizer_evaluations_count = evaluations
         sl%pde_replays = fn%replays
         sl%optimizer_message = opt%message
         sl%peak_candidate_negative_mass = fn%peak_negative_mass
         sl%peak_step_negative_mass = fn%peak_step_negative_mass
         sl%rejected_trials = fn%rejected
      end associate
   end function fit_slice

   function pr_parameter_values(self) result(v)
      class(lsv_parametric_result_t), intent(in) :: self
      real(dp), allocatable :: v(:, :)
      integer :: i
      allocate (v(size(self%slices), size(self%slices(1)%final_evaluation%parameters)))
      do i = 1, size(self%slices)
         v(i, :) = self%slices(i)%final_evaluation%parameters
      end do
   end function pr_parameter_values

   ! ---------------------------------------------------------------- market adapter

   !> snapshot one expiry and select the ordered quotes for interpolation
   function snapshot_slice(chain, index, selection) result(s)
      type(option_chain_t), intent(in) :: chain
      integer, intent(in) :: index, selection
      type(market_quote_slice_t) :: s
      integer, allocatable :: idx(:)
      integer :: n, i, j, t
      s%slice_id = chain%ids(index)
      s%maturity = chain%ttms(index)
      s%forward = chain%forwards(index)
      s%discount_factor = chain%discfactors(index)
      s%strikes = chain%strikes_ttms(index)%v
      s%option_types = chain%optiontypes_ttms(index)%v
      s%bid_ivs = chain%bid_ivs(index)%v
      s%ask_ivs = chain%ask_ivs(index)%v
      n = size(s%strikes)
      if (size(s%option_types) /= n .or. size(s%bid_ivs) /= n .or. size(s%ask_ivs) /= n) &
         error stop 'strikes, option types, bids and asks must align'
      if (any(s%option_types /= 'C' .and. s%option_types /= 'P')) error stop 'only standard C/P quotes are supported'
      if (any(s%bid_ivs <= 0.0_dp) .or. any(s%bid_ivs > s%ask_ivs)) error stop 'bid/ask IVs must be positive and ordered'
      idx = [(i, i = 1, n)]
      if (selection == QUOTES_OTM) idx = pack(idx, (s%option_types == 'P' .and. s%strikes < s%forward) .or. &
                                              (s%option_types == 'C' .and. s%strikes >= s%forward))
      if (size(idx) < 2) error stop 'fewer than two selected quotes'
      ! stable sort by strike
      do i = 2, size(idx)
         t = idx(i)
         j = i - 1
         do while (j >= 1)
            if (s%strikes(idx(j)) <= s%strikes(t)) exit
            idx(j + 1) = idx(j)
            j = j - 1
         end do
         idx(j + 1) = t
      end do
      s%selected_indices = idx
      s%selected_log_moneyness = log(s%strikes(idx)/s%forward)
      if (any(s%selected_log_moneyness(2:) - s%selected_log_moneyness(:size(idx) - 1) <= 0.0_dp)) &
         error stop 'duplicate normalized strikes among selected quotes'
   end function snapshot_slice

   !> LSVOptionChainAdapter from a chain with bid and ask IVs
   function new_lsv_option_chain_adapter(chain, quote_selection) result(a)
      type(option_chain_t), intent(in) :: chain
      integer, intent(in), optional :: quote_selection
      type(lsv_option_chain_adapter_t) :: a
      integer :: i
      if (present(quote_selection)) a%quote_selection = quote_selection
      if (.not. allocated(chain%bid_ivs) .or. .not. allocated(chain%ask_ivs)) &
         error stop 'OptionChain bid and ask implied volatilities are required'
      allocate (a%source_slices(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         a%source_slices(i) = snapshot_slice(chain, i, a%quote_selection)
      end do
   end function new_lsv_option_chain_adapter

   subroutine common_domain(a, lower, upper)
      type(lsv_option_chain_adapter_t), intent(in) :: a
      real(dp), intent(out) :: lower, upper
      integer :: i
      lower = -huge(1.0_dp); upper = huge(1.0_dp)
      do i = 1, size(a%source_slices)
         lower = max(lower, a%source_slices(i)%selected_log_moneyness(1))
         upper = min(upper, a%source_slices(i)%selected_log_moneyness(size(a%source_slices(i)%selected_log_moneyness)))
      end do
      if (lower >= upper) error stop 'selected quote slices have no common log-moneyness domain'
   end subroutine common_domain

   !> nodes across the common observed domain, the nearest pinned to ATM
   function ad_common_grid(self, size_) result(nodes)
      class(lsv_option_chain_adapter_t), intent(in) :: self
      integer, intent(in), optional :: size_
      real(dp), allocatable :: nodes(:)
      real(dp) :: lower, upper
      integer :: n
      n = 21
      if (present(size_)) n = size_
      if (n < 2) error stop 'size must be an integer of at least two'
      call common_domain(self, lower, upper)
      nodes = linspace(lower, upper, n)
      if (lower <= 0.0_dp .and. 0.0_dp <= upper) nodes(minloc(abs(nodes), 1)) = 0.0_dp
      if (any(nodes(2:) - nodes(:n - 1) <= 0.0_dp)) &
         error stop 'grid cannot resolve distinct log-moneyness nodes within the overlap'
   end function ad_common_grid

   !> interpolate bid, ask and mid IVs onto the common log-moneyness grid
   function ad_build_input(self, log_moneyness, grid_size) result(inp)
      class(lsv_option_chain_adapter_t), intent(in) :: self
      real(dp), intent(in), optional :: log_moneyness(:)
      integer, intent(in), optional :: grid_size
      type(lsv_calibration_input_t) :: inp
      real(dp), allocatable :: nodes(:), mids(:, :), bid(:), ask(:), xs(:), times(:)
      real(dp) :: lower, upper, tol
      integer :: i, k, n, m
      if (present(log_moneyness)) then
         nodes = log_moneyness
         if (size(nodes) < 2) error stop 'log_moneyness must contain at least two increasing points'
         if (any(nodes(2:) - nodes(:size(nodes) - 1) <= 0.0_dp)) error stop 'log_moneyness must contain at least two increasing points'
         call common_domain(self, lower, upper)
         tol = 64.0_dp*epsilon(1.0_dp)*max(1.0_dp, abs(lower), abs(upper))
         if (nodes(1) < lower - tol .or. nodes(size(nodes)) > upper + tol) &
            error stop 'log_moneyness lies outside the common observed domain'
         nodes = min(max(nodes, lower), upper)
         if (any(nodes(2:) - nodes(:size(nodes) - 1) <= 0.0_dp)) &
            error stop 'log_moneyness nodes coincide at an observed domain endpoint'
      else
         if (present(grid_size)) then
            nodes = self%common_log_moneyness_grid(grid_size)
         else
            nodes = self%common_log_moneyness_grid()
         end if
      end if
      n = size(self%source_slices)
      m = size(nodes)
      allocate (inp%bid_ivs(n, m), inp%ask_ivs(n, m), mids(n, m), times(n))
      do i = 1, n
         associate (row => self%source_slices(i))
            xs = row%selected_log_moneyness
            bid = row%bid_ivs(row%selected_indices)
            ask = row%ask_ivs(row%selected_indices)
            do k = 1, m
               inp%bid_ivs(i, k) = interp1(nodes(k), xs, bid)
               inp%ask_ivs(i, k) = interp1(nodes(k), xs, ask)
               mids(i, k) = interp1(nodes(k), xs, 0.5_dp*(bid + ask))
            end do
            times(i) = row%maturity
         end associate
      end do
      inp%source_slices = self%source_slices
      inp%quote_selection = self%quote_selection
      inp%log_moneyness = nodes
      inp%target = new_implied_vol_target(times, exp(nodes), mids)
   end function ad_build_input

   !> Dupire local variance at fixed K/F from the normalized target calls
   function ci_recover_dupire(self, repair_policy, jump) result(r)
      class(lsv_calibration_input_t), intent(in) :: self
      type(dupire_repair_policy_t), intent(in), optional :: repair_policy
      type(fixed_log_forward_jump_t), intent(in), optional :: jump
      type(dupire_result_t) :: r
      type(dupire_recoverer_t) :: rec
      type(call_surface_t) :: calls
      calls = new_call_surface(self%target%times, self%target%strikes, self%target%target_calls)
      if (present(jump)) then
         r = rec%jump_adjusted(calls, jump, repair_policy)
      else
         r = rec%continuous(calls, repair_policy)
      end if
   end function ci_recover_dupire

   ! ---------------------------------------------------------------- pipeline

   !> names of failed checks in the historical order (comma separated)
   function acc_failed_checks(self) result(names)
      class(lsv_market_acceptance_t), intent(in) :: self
      character(len=:), allocatable :: names
      names = ''
      associate (c => self%criteria)
         if (.not. (self%dupire_repaired_fraction <= c%max_dupire_repaired_fraction)) call add('dupire_repair')
         if (.not. (maxval(self%pde_target_iv_rmse) <= c%max_pde_target_iv_rmse)) call add('pde_target_iv')
         if (.not. (maxval(self%pde_mc_iv_rmse) <= c%max_pde_mc_iv_rmse)) call add('pde_mc_iv')
         if (.not. (maxval(self%pde_mass_errors) <= c%max_pde_mass_error)) call add('pde_mass')
         if (.not. (maxval(self%pde_negative_masses) <= c%max_pde_negative_mass)) call add('pde_negative_mass')
         if (.not. (maxval(abs(self%mc_forward_z_scores)) <= c%max_abs_mc_forward_z)) call add('mc_martingale')
         if (.not. (self%market_spread_coverage >= c%min_market_spread_coverage)) call add('market_spread')
         if (c%max_pde_boundary_mass >= 0.0_dp) then
            if (.not. (size(self%pde_boundary_masses) > 0 .and. all(self%pde_boundary_masses >= 0.0_dp .and. &
                                                                     self%pde_boundary_masses <= c%max_pde_boundary_mass))) &
               call add('pde_boundary_mass')
         end if
      end associate
   contains
      subroutine add(name)
         character(len=*), intent(in) :: name
         if (len(names) > 0) names = names//', '
         names = names//name
      end subroutine add
   end function acc_failed_checks

   logical function acc_passed(self)
      class(lsv_market_acceptance_t), intent(in) :: self
      acc_passed = len(self%failed_checks()) == 0
   end function acc_passed

   !> LSVMarketPipeline.run: snapshot quotes, recover Dupire variance, fit leverage, replay by
   !> PDE and Monte Carlo and evaluate the acceptance checks
   function pipeline_run(self, chain, params, grid_size, quote_selection, repair_policy, historical_dupire_endpoints, &
                         calibration_steps_per_interval, initial_parameters) result(res)
      class(lsv_market_pipeline_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      integer, intent(in), optional :: grid_size, quote_selection
      type(dupire_repair_policy_t), intent(in), optional :: repair_policy
      logical, intent(in), optional :: historical_dupire_endpoints
      integer, intent(in), optional :: calibration_steps_per_interval(:)
      real(dp), intent(in), optional :: initial_parameters(:, :)
      type(lsv_market_pipeline_result_t) :: res
      type(lsv_option_chain_adapter_t) :: adapter
      type(local_vol_surface_t) :: buckets
      type(option_chain_t) :: batch
      type(lsv_mc_result_t) :: mc
      type(vec_t), allocatable :: k(:)
      type(cvec_t), allocatable :: ty(:)
      real(dp), allocatable :: pde_iv(:, :), mc_iv(:, :), z(:), fwd(:), df(:)
      character(len=16), allocatable :: ids(:)
      real(dp) :: difference, scale
      integer :: gs, i, n, nr, nk
      logical :: hist
      gs = 11
      if (present(grid_size)) gs = grid_size
      hist = .false.
      if (present(historical_dupire_endpoints)) hist = historical_dupire_endpoints
      adapter = new_lsv_option_chain_adapter(chain, quote_selection)
      res%market = adapter%build_calibration_input(grid_size=gs)
      if (res%market%log_moneyness(1) < self%calibrator%grid%x%nodes(1) .or. &
          res%market%log_moneyness(size(res%market%log_moneyness)) > self%calibrator%grid%x%nodes(self%calibrator%grid%nx())) &
         error stop 'the calibration and repricing grids must contain the common market strikes'
      if (self%pde_pricer%has_grid) then
         if (res%market%log_moneyness(1) < self%pde_pricer%grid%x%nodes(1) .or. &
             res%market%log_moneyness(size(res%market%log_moneyness)) > self%pde_pricer%grid%x%nodes(self%pde_pricer%grid%nx())) &
            error stop 'the calibration and repricing grids must contain the common market strikes'
      end if
      res%dupire = res%market%recover_dupire(repair_policy)
      buckets = res%dupire%to_local_vol_surface(historical_endpoints=hist)
      res%prefit_local_volatility = new_local_vol_surface(buckets%times, new_grid1d(res%market%log_moneyness), buckets%values)
      res%calibration = self%calibrator%calibrate(params, res%market%target, res%prefit_local_volatility, &
                                                  calibration_steps_per_interval, initial_parameters)
      nr = size(res%market%source_slices)
      nk = size(res%market%target%strikes)
      allocate (k(nr), ty(nr), fwd(nr), df(nr), ids(nr))
      do i = 1, nr
         associate (row => res%market%source_slices(i))
            k(i)%v = [row%strikes, row%forward*res%market%target%strikes]
            allocate (ty(i)%v(size(row%strikes) + nk))
            ty(i)%v(:size(row%strikes)) = row%option_types
            ty(i)%v(size(row%strikes) + 1:) = 'C'
            fwd(i) = row%forward
            df(i) = row%discount_factor
            ids(i) = row%slice_id
         end associate
      end do
      batch = new_option_chain(res%market%target%times, fwd, k, ty, ids=ids, discfactors=df)
      res%pde = self%pde_pricer%price_chain_detailed(batch, res%calibration%model)
      mc = lsv_mc_price_chain(batch, res%calibration%model, self%mc_config)
      allocate (res%original(nr), res%normalized(nr), z(nr), pde_iv(nr, nk), mc_iv(nr, nk))
      do i = 1, nr
         n = size(res%market%source_slices(i)%strikes)
         res%original(i) = price_slice(i, 1, n, 1.0_dp)
         scale = res%market%source_slices(i)%forward*res%market%source_slices(i)%discount_factor
         res%normalized(i) = price_slice(i, n + 1, n + nk, scale)
         difference = mc%expiries(i)%forward_mean - res%market%source_slices(i)%forward
         if (mc%expiries(i)%forward_standard_error == 0.0_dp) then
            z(i) = merge(0.0_dp, sign(huge(1.0_dp), difference), difference == 0.0_dp)
         else
            z(i) = difference/mc%expiries(i)%forward_standard_error
         end if
         pde_iv(i, :) = res%normalized(i)%pde_implied_vols
         mc_iv(i, :) = res%normalized(i)%mc_implied_vols
      end do
      res%acceptance%criteria = self%criteria
      res%acceptance%dupire_repaired_fraction = real(count(res%dupire%repaired_mask .and. res%dupire%interior_mask), dp)/ &
                                                real(max(count(res%dupire%interior_mask), 1), dp)
      res%acceptance%pde_target_iv_rmse = sqrt(sum((pde_iv - res%market%target%implied_volatilities)**2, dim=2)/nk)
      res%acceptance%pde_mc_iv_rmse = sqrt(sum((pde_iv - mc_iv)**2, dim=2)/nk)
      res%acceptance%pde_mass_errors = abs(res%pde%expiries%mass - 1.0_dp)
      res%acceptance%pde_negative_masses = res%pde%expiries%negative_mass
      res%acceptance%pde_boundary_masses = res%pde%boundary_mass%absolute_total
      res%acceptance%mc_forward_z_scores = z
      res%acceptance%market_spread_coverage = real(count(res%market%bid_ivs <= pde_iv .and. pde_iv <= res%market%ask_ivs), dp)/ &
                                              real(size(pde_iv), dp)
   contains
      function price_slice(e, first, last, sc) result(s)
         integer, intent(in) :: e, first, last
         real(dp), intent(in) :: sc
         type(lsv_market_price_slice_t) :: s
         s%pde_prices = res%pde%prices(e)%v(first:last)/sc
         s%mc_prices = mc%prices(e)%v(first:last)/sc
         s%mc_standard_errors = mc%standard_errors(e)%v(first:last)/sc
         s%pde_implied_vols = res%pde%implied_vols(e)%v(first:last)
         s%mc_implied_vols = mc%implied_vols(e)%v(first:last)
      end function price_slice
   end function pipeline_run

end module svm_lsv_fitters
