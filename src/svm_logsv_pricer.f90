!> Pricer for the log-normal SV model with quadratic drift (LogSV): Fourier pricing of
!> option chains by the second-order affine expansion, densities, Monte Carlo pricing
!> and calibration to implied volatilities.
!>
!> Translates stochvolmodels/pricers/logsv_pricer.py: LogSVPricer.price_chain,
!> prepare_fourier, model_mc_price_chain, calibrate_model_params_to_chain,
!> simulate_terminal_values, logsv_pdfs, logsv_chain_pricer, logsv_mc_chain_pricer
!> (_fixed_randoms), v0_implied, set_vol_scaler, on the legacy uniform Fourier grid and
!> with controlled quadrature (fourier={} in Python).
!>
!> Reference: A. Sepp and P. Rakhmonov (2024), IJTAF 26(8), 2450003.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_pricer
   use svm_kinds, only: dp, nan, is_finite, VAR_LOG_RETURN, VAR_Q_VAR, VAR_SIGMA
   use svm_utils, only: vec_t, flatten, searchsorted_left
   use svm_option_chain, only: option_chain_t, slice_to_chain
   use svm_mgf_pricer, only: get_phi_grid_size, get_transform_var_grid, vanilla_slice_pricer_with_mgf_grid, &
                             slice_qvar_pricer_with_a_grid, pdf_with_mgf_grid
   use svm_logsv_params, only: logsv_params_t, backbone_schedule
   use svm_logsv_affine, only: EXPANSION_FIRST, EXPANSION_SECOND, get_expansion_n, compute_logsv_a_mgf_grid, &
                               get_init_conditions_a
   use svm_logsv_simulation, only: random_block_t, simulate_logsv_x_vol_terminal, get_randoms_for_chain_valuation
   use svm_logsv_moments, only: fit_model_vol_backbone_to_varswaps
   use svm_mc_payoffs, only: compute_mc_vars_payoff
   use svm_optimize, only: objective_t, minimize_slsqp
   use svm_random, only: rng_t
   use svm_fourier_quadrature, only: chain_transform_t, fourier_settings_t, fourier_plan_t, &
                                     quadrature_diagnostics_t, integrate_vanilla_chain
   use svm_fourier_calibration, only: fourier_model_t, fourier_calibration_t
   use svm_logsv_sensitivities, only: calibration_transform_jacobian
   use svm_prepared_fourier, only: prepared_model_t, prepared_fourier_grid_t
   implicit none
   private

   !> which parameters are calibrated
   integer, parameter, public :: LOGSV_PARAMS4 = 1  !< sigma0, theta, beta, volvol; kappa1, kappa2 fixed
   integer, parameter, public :: LOGSV_PARAMS5 = 2  !< sigma0, theta, kappa1, beta, volvol; kappa2 = kappa1/theta
   integer, parameter, public :: LOGSV_PARAMS6 = 3  !< all six (extension: not supported by the Python codec)
   integer, parameter, public :: LOGSV_PARAMS_WITH_VARSWAP_FIT = 4  !< beta, volvol; backbone fit to var swaps

   !> calibration constraints (Theorem 3.7 and the fourth-moment condition)
   integer, parameter, public :: CONSTRAINT_NONE = 1
   integer, parameter, public :: CONSTRAINT_MMA_MARTINGALE = 2          !< kappa2 >= beta
   integer, parameter, public :: CONSTRAINT_INVERSE_MARTINGALE = 3      !< kappa2 >= 2 beta
   integer, parameter, public :: CONSTRAINT_MMA_MARTINGALE_MOMENT4 = 4  !< and kappa >= 1.5 vartheta^2
   integer, parameter, public :: CONSTRAINT_INVERSE_MARTINGALE_MOMENT4 = 5

   !> model values inside the calibration objective
   integer, parameter, public :: ENGINE_ANALYTIC = 1, ENGINE_MC = 2

   !> calibration objective of Eq. (6.3)
   type, extends(objective_t) :: logsv_objective_t
      type(option_chain_t) :: chain
      type(logsv_params_t) :: params0
      integer :: calibration_type = LOGSV_PARAMS5
      integer :: constraints_type = CONSTRAINT_NONE
      integer :: engine = ENGINE_ANALYTIC
      real(dp) :: vol_scaler = 0.0_dp
      integer :: max_phi = 1000
      logical :: historical_backbone_order = .false.
      real(dp), allocatable :: market_vols(:), weights(:), varswap_strikes(:)
      type(random_block_t), allocatable :: blocks(:)
      integer :: invalid = 0
   contains
      procedure :: f => logsv_objective_f
      procedure :: c => logsv_objective_c
      procedure :: parse => logsv_parse
   end type logsv_objective_t

   !> LogSV log-return transforms of one parameter set at the chain expiries
   type, extends(chain_transform_t), public :: logsv_transform_t
      type(logsv_params_t) :: params
      real(dp), allocatable :: ttms(:)
      logical :: is_spot_measure = .true.
      integer :: expansion_order = EXPANSION_SECOND
   contains
      procedure :: log_mgfs => logsv_transform_log_mgfs
   end type logsv_transform_t

   !> LogSV hooks of a prepared grid: expansion coefficients A(T) with
   !> log M = sum_k A_k (sigma0 - theta)^k
   type, extends(prepared_model_t), public :: logsv_prepared_model_t
      type(logsv_params_t) :: params
      logical :: is_spot_measure = .true.
      integer :: expansion_order = EXPANSION_SECOND
   contains
      procedure :: coefficients => logsv_prepared_coefficients
      procedure :: state_basis => logsv_prepared_basis
   end type logsv_prepared_model_t

   !> LogSV model for the controlled Fourier calibration: the codec of logsv_objective_t
   type, extends(fourier_model_t) :: logsv_fourier_model_t
      type(logsv_objective_t) :: codec
   contains
      procedure :: transform => logsv_model_transform
      procedure :: jacobian => logsv_model_jacobian
      procedure :: constraints => logsv_model_constraints
   end type logsv_fourier_model_t

   public :: set_vol_scaler, v0_implied, logsv_controlled_chain_pricer, logsv_prepare_fourier
   public :: logsv_chain_log_mgfs, logsv_chain_pricer, logsv_price_chain, logsv_price_slice, logsv_price_vanilla
   public :: logsv_compute_model_ivols_for_chain, logsv_pdfs
   public :: logsv_mc_chain_pricer, logsv_mc_chain_pricer_fixed_randoms, logsv_model_mc_price_chain
   public :: logsv_simulate_terminal_values, logsv_calibrate_model_params_to_chain
   public :: LOGSV_BTC_PARAMS

contains

   subroutine logsv_transform_log_mgfs(self, phi, values, ok, msg)
      class(logsv_transform_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      complex(dp), allocatable :: lm(:, :), z(:)
      allocate (z(size(phi)))
      z = (0.0_dp, 0.0_dp)
      call logsv_chain_log_mgfs(self%params, self%ttms, phi, z, z, lm, self%expansion_order, self%is_spot_measure, &
                                ok=ok)
      values = transpose(lm)
      msg = ''
      if (.not. ok) msg = 'LogSV coefficient integration failed'
   end subroutine logsv_transform_log_mgfs

   subroutine logsv_prepared_coefficients(self, phi, ttms, values, ok, msg)
      class(logsv_prepared_model_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      real(dp), intent(in) :: ttms(:)
      complex(dp), allocatable, intent(out) :: values(:, :, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      complex(dp), allocatable :: lm(:, :), z(:), c(:, :, :)
      integer :: i
      allocate (z(size(phi)))
      z = (0.0_dp, 0.0_dp)
      call logsv_chain_log_mgfs(self%params, ttms, phi, z, z, lm, self%expansion_order, self%is_spot_measure, &
                                ok=ok, coefficients=c)
      allocate (values(size(ttms), size(phi), size(c, 2)))
      do i = 1, size(ttms)
         values(i, :, :) = c(:, :, i)
      end do
      msg = ''
      if (.not. ok) msg = 'LogSV coefficient integration failed'
   end subroutine logsv_prepared_coefficients

   !> powers of the initial volatility displacement y = sigma0 - theta (_state_basis)
   subroutine logsv_prepared_basis(self, state, n_terms, basis, dbasis)
      class(logsv_prepared_model_t), intent(in) :: self
      real(dp), intent(in) :: state
      integer, intent(in) :: n_terms
      complex(dp), intent(out) :: basis(n_terms), dbasis(n_terms)
      real(dp) :: y, y2
      y = state - self%params%theta
      y2 = y*y
      if (n_terms == 3) then
         basis = cmplx([1.0_dp, y, y2], 0.0_dp, dp)
         dbasis = cmplx([0.0_dp, 1.0_dp, 2.0_dp*y], 0.0_dp, dp)
      else if (n_terms == 5) then
         basis = cmplx([1.0_dp, y, y2, y2*y, y2*y2], 0.0_dp, dp)
         dbasis = cmplx([0.0_dp, 1.0_dp, 2.0_dp*y, 3.0_dp*y2, 4.0_dp*(y2*y)], 0.0_dp, dp)
      else
         error stop 'LogSV expansion requires three or five coefficients'
      end if
   end subroutine logsv_prepared_basis

   !> reusable controlled grid for vanilla quotes at the chain expiries
   !> (LogSVPricer.prepare_fourier): fixes the measure, expansion order and calendar
   !> backbone; the saved coefficients price initial-volatility scenarios (state = sigma0)
   !> and give the sigma0 sensitivity and forward delta and gamma
   subroutine logsv_prepare_fourier(chain, params, grid, ok, msg, fourier, is_spot_measure, expansion_order)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      type(prepared_fourier_grid_t), intent(out) :: grid
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_settings_t), intent(in), optional :: fourier
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: expansion_order
      type(logsv_prepared_model_t) :: model
      type(fourier_settings_t) :: controls
      if (present(fourier)) controls = fourier
      model%params = params
      if (present(is_spot_measure)) model%is_spot_measure = is_spot_measure
      if (present(expansion_order)) model%expansion_order = expansion_order
      call grid%prepare(model, chain, model%is_spot_measure, controls, params%sigma0, &
                        get_expansion_n(model%expansion_order), 9, ok, msg, nonnegative_state=.true.)
   end subroutine logsv_prepare_fourier

   !> controlled Fourier prices of the chain on one adaptive grid shared by all expiries
   !> (logsv_chain_pricer with a fourier settings mapping)
   function logsv_controlled_chain_pricer(params, chain, settings, is_spot_measure, expansion_order, ok) &
      result(prices)
      type(logsv_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      type(fourier_settings_t), intent(in) :: settings
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: expansion_order
      logical, intent(out), optional :: ok
      type(vec_t), allocatable :: prices(:)
      type(logsv_transform_t) :: tr
      type(fourier_plan_t) :: plan
      type(quadrature_diagnostics_t) :: diag
      character(len=:), allocatable :: msg
      logical :: ok_
      tr%params = params
      tr%ttms = chain%ttms
      if (present(is_spot_measure)) tr%is_spot_measure = is_spot_measure
      if (present(expansion_order)) tr%expansion_order = expansion_order
      call integrate_vanilla_chain(tr, chain%ttms, chain%forwards, chain%discfactors, chain%strikes_ttms, &
                                   chain%optiontypes_ttms, tr%is_spot_measure, [settings], plan, prices, diag, ok_, msg)
      if (present(ok)) then
         ok = ok_
      else if (.not. ok_) then
         write (*, '(a)') 'LogSV controlled Fourier pricing failed: '//msg
         error stop 1
      end if
   end function logsv_controlled_chain_pricer

   subroutine logsv_model_transform(self, vector, ttms, phi, values, ok, msg)
      class(logsv_fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:), ttms(:)
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      complex(dp), allocatable :: lm(:, :), z(:)
      allocate (z(size(phi)))
      z = (0.0_dp, 0.0_dp)
      call logsv_chain_log_mgfs(self%codec%parse(vector), ttms, phi, z, z, lm, ok=ok)
      values = transpose(lm)
      msg = ''
      if (.not. ok) msg = 'LogSV coefficient integration failed'
   end subroutine logsv_model_transform

   subroutine logsv_model_jacobian(self, vector, ttms, phi, logs, ders, ok, msg)
      class(logsv_fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:), ttms(:)
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: logs(:, :), ders(:, :, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      call calibration_transform_jacobian(self%codec%parse(vector), ttms, phi, &
                                          self%codec%calibration_type == LOGSV_PARAMS5, logs, ders, ok, msg)
   end subroutine logsv_model_jacobian

   function logsv_model_constraints(self, vector) result(c)
      class(logsv_fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:)
      real(dp), allocatable :: c(:)
      c = self%codec%c(vector)
   end function logsv_model_constraints

   !> parameters calibrated to the BTC test chain in the Python package
   function LOGSV_BTC_PARAMS() result(p)
      type(logsv_params_t) :: p
      p%sigma0 = 0.8376_dp; p%theta = 1.0413_dp; p%kappa1 = 3.1844_dp; p%kappa2 = 3.058_dp
      p%beta = 0.1514_dp; p%volvol = 1.8458_dp
   end function LOGSV_BTC_PARAMS

   !> Fourier cutoff scaler sigma0 sqrt(min(ttm, 0.5/12))
   pure real(dp) function set_vol_scaler(sigma0, ttm)
      real(dp), intent(in) :: sigma0, ttm
      set_vol_scaler = sigma0*sqrt(min(ttm, 0.5_dp/12.0_dp))
   end function set_vol_scaler

   !> short-maturity approximation for sigma0 given the ATM vol
   pure real(dp) function v0_implied(atm, beta, volvol, theta, kappa1, ttm) result(v0)
      real(dp), intent(in) :: atm, beta, volvol, theta, kappa1, ttm
      real(dp) :: beta2, volvol2, vartheta2, numer, denumer
      beta2 = beta*beta
      volvol2 = volvol*volvol
      vartheta2 = beta2 + volvol2
      if (abs(beta) > 1.0_dp) then
         v0 = atm - vartheta2*ttm/4.0_dp
      else
         numer = -24.0_dp - beta2*ttm - 2.0_dp*vartheta2*ttm + 12.0_dp*kappa1*ttm + &
                 sqrt((24.0_dp + beta2*ttm + 2.0_dp*vartheta2*ttm - 12.0_dp*kappa1*ttm)**2 - &
                      288.0_dp*beta*ttm*(-2.0_dp*atm + theta*kappa1*ttm))
         denumer = 12.0_dp*beta*ttm
         if (abs(denumer) > 1e-10_dp) then
            v0 = numer/denumer
         else
            v0 = atm - (beta**2 + volvol**2)*ttm/4.0_dp
         end if
      end if
   end function v0_implied

   !> log-MGFs of the requested state variable at each maturity, one column per ttm.
   !> Without a backbone coefficients are carried forward from the previous maturity;
   !> with loading changes each expiry is marched backward through them.
   subroutine logsv_chain_log_mgfs(params, ttms, phi_grid, psi_grid, theta_grid, log_mgfs, expansion_order, &
                                   is_spot_measure, historical_backbone_order, ok, coefficients, is_stiff_solver, &
                                   is_analytic)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttms(:)
      complex(dp), intent(in) :: phi_grid(:), psi_grid(:), theta_grid(:)
      complex(dp), allocatable, intent(out) :: log_mgfs(:, :)
      integer, intent(in), optional :: expansion_order
      logical, intent(in), optional :: is_spot_measure, historical_backbone_order
      logical, intent(out) :: ok
      logical, intent(in), optional :: is_stiff_solver, is_analytic   !< BDF solver; semi-analytic path
      !> expansion coefficients A(T) per node, term and expiry (_chain_transforms with return_coefficients)
      complex(dp), allocatable, intent(out), optional :: coefficients(:, :, :)
      real(dp), allocatable :: ends(:), etas(:)
      complex(dp), allocatable :: state(:, :), values(:), last(:, :)
      integer :: eo, it, n
      logical :: spot, hist, ok_i
      real(dp) :: previous, eta
      eo = EXPANSION_SECOND; spot = .true.; hist = .false.
      if (present(expansion_order)) eo = expansion_order
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(historical_backbone_order)) hist = historical_backbone_order
      ok = .true.
      n = size(phi_grid)
      call backbone_schedule(params, ttms(size(ttms):size(ttms)), ends, etas)
      allocate (log_mgfs(n, size(ttms)), state(n, get_expansion_n(eo)))
      if (present(coefficients)) allocate (coefficients(n, get_expansion_n(eo), size(ttms)))
      state = (0.0_dp, 0.0_dp)
      previous = 0.0_dp
      do it = 1, size(ttms)
         if (hist .or. size(ends) == 1) then
            if (hist) then
               eta = params%get_vol_backbone_eta(ttms(it))
            else
               eta = etas(1)
            end if
            call solve(ttms(it) - previous, state, eta, values, ok_i)
            if (present(coefficients)) coefficients(:, :, it) = state
         else
            call backward_transform(ttms(it), values, ok_i)
            if (present(coefficients)) coefficients(:, :, it) = last
         end if
         ok = ok .and. ok_i
         log_mgfs(:, it) = values
         previous = ttms(it)
      end do
   contains
      subroutine solve(ttm, a, eta_, vals, ok_)
         real(dp), intent(in) :: ttm, eta_
         complex(dp), allocatable, intent(inout) :: a(:, :)
         complex(dp), allocatable, intent(out) :: vals(:)
         logical, intent(out) :: ok_
         complex(dp), allocatable :: a1(:, :)
         call compute_logsv_a_mgf_grid(ttm, phi_grid, psi_grid, theta_grid, params%sigma0, params%theta, &
                                       params%kappa1, params%kappa2, params%beta, params%volvol, a1, vals, &
                                       expansion_order=eo, a_t0=a, is_spot_measure=spot, vol_backbone_eta=eta_, ok=ok_, &
                                       is_stiff_solver=is_stiff_solver, is_analytic=is_analytic)
         call move_alloc(a1, a)
      end subroutine solve
      subroutine backward_transform(maturity, vals, ok_)
         real(dp), intent(in) :: maturity
         complex(dp), allocatable, intent(out) :: vals(:)
         logical, intent(out) :: ok_
         complex(dp), allocatable :: a(:, :)
         real(dp) :: right, left
         integer :: i
         logical :: okk
         ok_ = .true.
         allocate (a(n, get_expansion_n(eo)))
         a = (0.0_dp, 0.0_dp)
         right = maturity
         do i = searchsorted_left(ends, maturity), 1, -1
            left = 0.0_dp
            if (i > 1) left = ends(i - 1)
            call solve(right - left, a, etas(i), vals, okk)
            ok_ = ok_ .and. okk
            right = left
         end do
         call move_alloc(a, last)
      end subroutine backward_transform
   end subroutine logsv_chain_log_mgfs

   !> Fourier prices of the chain: one array of discounted premiums per maturity.
   !> vol_scaler fixes the cutoff 5.6/vol_scaler and max_phi the number of nodes.
   function logsv_chain_pricer(params, chain, is_spot_measure, expansion_order, variable_type, vol_scaler, &
                               max_phi, historical_backbone_order, ok, fourier, is_stiff_solver, is_analytic) &
      result(prices)
      type(logsv_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      logical, intent(in), optional :: is_spot_measure, historical_backbone_order
      integer, intent(in), optional :: expansion_order, variable_type, max_phi
      real(dp), intent(in), optional :: vol_scaler
      logical, intent(out), optional :: ok
      type(fourier_settings_t), intent(in), optional :: fourier   !< controlled quadrature (Python fourier={})
      logical, intent(in), optional :: is_stiff_solver, is_analytic   !< BDF solver; semi-analytic path (legacy grid)
      type(vec_t), allocatable :: prices(:)
      complex(dp), allocatable :: phi(:), psi(:), theta(:), log_mgfs(:, :)
      real(dp) :: vs
      integer :: vt, nphi, i
      logical :: spot, ok_
      spot = .true.; vt = VAR_LOG_RETURN
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(variable_type)) vt = variable_type
      if (present(fourier)) then
         if (vt /= VAR_LOG_RETURN) error stop 'controlled LogSV pricing requires log-return vanillas'
         if (present(vol_scaler) .or. present(max_phi)) error stop 'fourier conflicts with vol_scaler and max_phi'
         if (present(historical_backbone_order)) then
            if (historical_backbone_order) error stop 'historical_backbone_order requires legacy Fourier pricing'
         end if
         prices = logsv_controlled_chain_pricer(params, chain, fourier, spot, expansion_order, ok)
         return
      end if
      nphi = -1
      if (present(max_phi)) nphi = max_phi
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = set_vol_scaler(params%sigma0, minval(chain%ttms))
         if (nphi < 0 .and. vt == VAR_LOG_RETURN) nphi = get_phi_grid_size(vs)
      end if
      if (.not. is_finite(vs) .or. vs <= 0.0_dp) error stop 'vol_scaler must be finite and positive'
      if (nphi < 0) nphi = 1000
      if (nphi < 2) error stop 'max_phi must be an integer of at least two'
      call get_transform_var_grid(vt, spot, nphi, vs, phi_grid=phi, psi_grid=psi, theta_grid=theta)
      call logsv_chain_log_mgfs(params, chain%ttms, phi, psi, theta, log_mgfs, expansion_order, spot, &
                                historical_backbone_order, ok_, is_stiff_solver=is_stiff_solver, is_analytic=is_analytic)
      allocate (prices(chain%n_slices()))
      do i = 1, chain%n_slices()
         select case (vt)
         case (VAR_LOG_RETURN)
            prices(i)%v = vanilla_slice_pricer_with_mgf_grid(log_mgfs(:, i), phi, chain%forwards(i), &
                                                             chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                                             chain%discfactors(i), spot)
         case (VAR_Q_VAR)
            prices(i)%v = slice_qvar_pricer_with_a_grid(log_mgfs(:, i), psi, chain%ttms(i), chain%strikes_ttms(i)%v, &
                                                        chain%optiontypes_ttms(i)%v, chain%forwards(i), &
                                                        chain%discfactors(i))
         case default
            error stop 'logsv_chain_pricer: variable type not implemented'
         end select
      end do
      if (present(ok)) then
         ok = ok_
      else if (.not. ok_) then
         error stop 'LogSV coefficient integration failed'
      end if
   end function logsv_chain_pricer

   !> LogSVPricer.price_chain
   function logsv_price_chain(chain, params, is_spot_measure) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      logical, intent(in), optional :: is_spot_measure
      type(vec_t), allocatable :: prices(:)
      prices = logsv_chain_pricer(params, chain, is_spot_measure)
   end function logsv_price_chain

   !> model implied vols of the chain (ModelPricer.compute_model_ivols_for_chain)
   function logsv_compute_model_ivols_for_chain(chain, params, is_spot_measure, vol_scaler, max_phi, &
                                                historical_backbone_order, prices, ok) result(ivols)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      logical, intent(in), optional :: is_spot_measure, historical_backbone_order
      real(dp), intent(in), optional :: vol_scaler
      integer, intent(in), optional :: max_phi
      type(vec_t), allocatable, intent(out), optional :: prices(:)
      logical, intent(out), optional :: ok
      type(vec_t), allocatable :: ivols(:), p(:)
      p = logsv_chain_pricer(params, chain, is_spot_measure, vol_scaler=vol_scaler, max_phi=max_phi, &
                             historical_backbone_order=historical_backbone_order, ok=ok)
      ivols = chain%compute_model_ivols_from_chain_data(p)
      if (present(prices)) call move_alloc(p, prices)
   end function logsv_compute_model_ivols_for_chain

   !> price one slice; returns prices and implied vols (ModelPricer.price_slice)
   subroutine logsv_price_slice(params, ttm, forward, strikes, optiontypes, prices, ivols, discfactor, is_spot_measure)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm, forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), allocatable, intent(out) :: prices(:), ivols(:)
      real(dp), intent(in), optional :: discfactor
      logical, intent(in), optional :: is_spot_measure
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: p(:), v(:)
      chain = slice_to_chain(ttm, forward, strikes, optiontypes, discfactor)
      p = logsv_chain_pricer(params, chain, is_spot_measure)
      v = chain%compute_model_ivols_from_chain_data(p)
      prices = p(1)%v
      ivols = v(1)%v
   end subroutine logsv_price_slice

   !> price a single vanilla; returns price and implied vol (ModelPricer.price_vanilla)
   subroutine logsv_price_vanilla(params, ttm, forward, strike, optiontype, price, ivol, discfactor)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm, forward, strike
      character(len=*), intent(in) :: optiontype
      real(dp), intent(out) :: price, ivol
      real(dp), intent(in), optional :: discfactor
      real(dp), allocatable :: p(:), v(:)
      character(len=2) :: t(1)
      t(1) = optiontype
      call logsv_price_slice(params, ttm, forward, [strike], t, p, v, discfactor)
      price = p(1); ivol = v(1)
   end subroutine logsv_price_vanilla

   !> density of the log-return, the annualized quadratic variance or the volatility at ttm
   function logsv_pdfs(params, ttm, space_grid, is_spot_measure, expansion_order, variable_type, vol_scaler) &
      result(pdf)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm, space_grid(:)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: expansion_order, variable_type
      real(dp), intent(in), optional :: vol_scaler
      real(dp) :: pdf(size(space_grid))
      complex(dp), allocatable :: phi(:), psi(:), theta(:), a0(:, :), a(:, :), log_mgf(:), tgrid(:)
      real(dp), allocatable :: ends(:), etas(:)
      real(dp) :: vs, shift, scale, right, left
      integer :: vt, eo, i
      logical :: spot
      spot = .true.; vt = VAR_LOG_RETURN; eo = EXPANSION_SECOND
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(variable_type)) vt = variable_type
      if (present(expansion_order)) eo = expansion_order
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = set_vol_scaler(params%sigma0, ttm)
      end if
      call get_transform_var_grid(vt, spot, vol_scaler=vs, phi_grid=phi, psi_grid=psi, theta_grid=theta)
      a0 = get_init_conditions_a(phi, psi, theta, get_expansion_n(eo), vt)
      call backbone_schedule(params, [ttm], ends, etas)
      right = ttm
      do i = searchsorted_left(ends, ttm), 1, -1
         left = 0.0_dp
         if (i > 1) left = ends(i - 1)
         call compute_logsv_a_mgf_grid(right - left, phi, psi, theta, params%sigma0, params%theta, params%kappa1, &
                                       params%kappa2, params%beta, params%volvol, a, log_mgf, variable_type=vt, &
                                       expansion_order=eo, a_t0=a0, is_spot_measure=spot, vol_backbone_eta=etas(i))
         call move_alloc(a, a0)
         right = left
      end do
      select case (vt)
      case (VAR_LOG_RETURN)
         tgrid = phi; shift = 0.0_dp; scale = 1.0_dp
      case (VAR_Q_VAR)
         tgrid = psi; shift = 0.0_dp; scale = 1.0_dp/ttm
      case (VAR_SIGMA)
         tgrid = theta; shift = params%theta; scale = 1.0_dp
      case default
         error stop 'logsv_pdfs: unknown variable type'
      end select
      pdf = pdf_with_mgf_grid(log_mgf, tgrid, space_grid, shift, scale)
      pdf = pdf/scale
   end function logsv_pdfs

   !> Monte Carlo chain prices and standard errors. simulation_ttms (default chain%ttms)
   !> may insert unquoted loading changes, with one loading per simulation interval.
   subroutine logsv_mc_chain_pricer(chain, params, prices, stderrs, vol_backbone_etas, simulation_ttms, &
                                    is_spot_measure, nb_path, nb_steps_per_year, variable_type, rng)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      real(dp), intent(in), optional :: vol_backbone_etas(:), simulation_ttms(:)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: nb_path, nb_steps_per_year, variable_type
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: x(:), sigma(:), qvar(:), timeline(:), etas(:)
      integer :: np_, quote, it, i
      real(dp) :: ttm0
      np_ = 100000
      if (present(nb_path)) np_ = nb_path
      if (present(simulation_ttms)) then
         timeline = simulation_ttms
      else
         timeline = chain%ttms
      end if
      if (present(vol_backbone_etas)) then
         etas = vol_backbone_etas
      else
         allocate (etas(size(timeline)))
         etas = 1.0_dp
      end if
      if (size(etas) /= size(timeline)) error stop 'one loading per simulation interval is required'
      if (timeline(size(timeline)) /= chain%ttms(chain%n_slices())) &
         error stop 'simulation dates must end at the last quote'
      allocate (prices(chain%n_slices()), stderrs(chain%n_slices()))
      x = [(0.0_dp, i=1, np_)]
      qvar = x
      sigma = [(params%sigma0, i=1, np_)]
      ttm0 = 0.0_dp
      quote = 1
      do it = 1, size(timeline)
         call simulate_logsv_x_vol_terminal(timeline(it) - ttm0, x, sigma, qvar, params%theta, params%kappa1, &
                                            params%kappa2, params%beta, params%volvol, etas(it), is_spot_measure, &
                                            nb_steps_per_year, rng=rng)
         ttm0 = timeline(it)
         if (quote > chain%n_slices()) exit
         if (timeline(it) /= chain%ttms(quote)) cycle
         allocate (prices(quote)%v(size(chain%strikes_ttms(quote)%v)), stderrs(quote)%v(size(chain%strikes_ttms(quote)%v)))
         call compute_mc_vars_payoff(x, qvar, chain%ttms(quote), chain%forwards(quote), chain%strikes_ttms(quote)%v, &
                                     chain%optiontypes_ttms(quote)%v, prices(quote)%v, stderrs(quote)%v, &
                                     chain%discfactors(quote), variable_type)
         quote = quote + 1
      end do
      if (quote <= chain%n_slices()) error stop 'simulation dates must include every quote'
   end subroutine logsv_mc_chain_pricer

   !> LogSVPricer.model_mc_price_chain: MC prices with nb_steps steps per year (default 360),
   !> merging the backbone loading schedule into the simulation dates
   subroutine logsv_model_mc_price_chain(chain, params, prices, stderrs, is_spot_measure, variable_type, nb_path, &
                                         nb_steps, rng)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: variable_type, nb_path, nb_steps
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: times(:), etas(:)
      integer :: spy
      spy = 360
      if (present(nb_steps)) spy = nb_steps
      if (spy < 1) error stop 'nb_steps must be a positive integer in steps per year'
      call backbone_schedule(params, chain%ttms, times, etas)
      call logsv_mc_chain_pricer(chain, params, prices, stderrs, etas, times, is_spot_measure, nb_path, spy, &
                                 variable_type, rng)
   end subroutine logsv_model_mc_price_chain

   !> MC chain valuation reusing fixed random tapes (one block per maturity)
   subroutine logsv_mc_chain_pricer_fixed_randoms(chain, params, blocks, prices, stderrs, vol_backbone_etas, &
                                                  is_spot_measure, variable_type)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      type(random_block_t), intent(in) :: blocks(:)
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      real(dp), intent(in), optional :: vol_backbone_etas(:)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: variable_type
      real(dp), allocatable :: x(:), sigma(:), qvar(:), etas(:)
      integer :: np_, i, m
      real(dp) :: ttm0
      np_ = size(blocks(1)%w0, 1)
      if (present(vol_backbone_etas)) then
         etas = vol_backbone_etas
      else
         etas = params%get_vol_backbone_etas(chain%ttms)
      end if
      x = [(0.0_dp, i=1, np_)]
      qvar = x
      sigma = [(params%sigma0, i=1, np_)]
      allocate (prices(chain%n_slices()), stderrs(chain%n_slices()))
      ttm0 = 0.0_dp
      do i = 1, chain%n_slices()
         call simulate_logsv_x_vol_terminal(chain%ttms(i) - ttm0, x, sigma, qvar, params%theta, params%kappa1, &
                                            params%kappa2, params%beta, params%volvol, etas(i), is_spot_measure, &
                                            w0=blocks(i)%w0, w1=blocks(i)%w1, dt=blocks(i)%dt)
         ttm0 = chain%ttms(i)
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_mc_vars_payoff(x, qvar, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                     chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i), &
                                     variable_type)
      end do
   end subroutine logsv_mc_chain_pricer_fixed_randoms

   !> terminal log-return, volatility and quadratic variance across loading changes
   subroutine logsv_simulate_terminal_values(params, ttm, nb_path, x, sigma, qvar, is_spot_measure, rng)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      integer, intent(in) :: nb_path
      real(dp), allocatable, intent(out) :: x(:), sigma(:), qvar(:)
      logical, intent(in), optional :: is_spot_measure
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: ends(:), etas(:)
      real(dp) :: start
      integer :: i
      call backbone_schedule(params, [ttm], ends, etas)
      x = [(0.0_dp, i=1, nb_path)]
      qvar = x
      sigma = [(params%sigma0, i=1, nb_path)]
      start = 0.0_dp
      do i = 1, size(ends)
         call simulate_logsv_x_vol_terminal(ends(i) - start, x, sigma, qvar, params%theta, params%kappa1, &
                                            params%kappa2, params%beta, params%volvol, etas(i), is_spot_measure, rng=rng)
         start = ends(i)
      end do
   end subroutine logsv_simulate_terminal_values

   !----------------------------------------------------------------------------------
   ! calibration
   !----------------------------------------------------------------------------------

   !> optimizer vector -> parameters (_LogSvParameterCodec.parse)
   function logsv_parse(self, x) result(p)
      class(logsv_objective_t), intent(in) :: self
      real(dp), intent(in) :: x(:)
      type(logsv_params_t) :: p
      real(dp), allocatable :: etas(:)
      p = self%params0
      if (allocated(p%backbone_ttms)) deallocate (p%backbone_ttms, p%backbone_etas)
      select case (self%calibration_type)
      case (LOGSV_PARAMS4)
         p%sigma0 = x(1); p%theta = x(2); p%beta = x(3); p%volvol = x(4)
      case (LOGSV_PARAMS5)
         p%sigma0 = x(1); p%theta = x(2); p%kappa1 = x(3); p%beta = x(4); p%volvol = x(5)
         p%kappa2 = p%kappa1/p%theta
      case (LOGSV_PARAMS6)
         p%sigma0 = x(1); p%theta = x(2); p%kappa1 = x(3); p%kappa2 = x(4); p%beta = x(5); p%volvol = x(6)
      case (LOGSV_PARAMS_WITH_VARSWAP_FIT)
         p%beta = x(1); p%volvol = x(2)
         etas = fit_model_vol_backbone_to_varswaps(p, self%chain%ttms, self%varswap_strikes)
         call p%set_vol_backbone(self%chain%ttms, etas)
      case default
         error stop 'unknown LogSV calibration type'
      end select
   end function logsv_parse

   !> weighted squared implied-vol error of Eq. (6.3); numerically invalid trials get 1e12
   function logsv_objective_f(self, x) result(loss)
      class(logsv_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: loss
      type(logsv_params_t) :: p
      type(vec_t), allocatable :: vols(:), prices(:), stderrs(:)
      real(dp), allocatable :: flat(:)
      logical, allocatable :: active(:)
      logical :: ok
      p = self%parse(x)
      ok = .true.
      if (self%engine == ENGINE_ANALYTIC) then
         vols = logsv_compute_model_ivols_for_chain(self%chain, p, vol_scaler=self%vol_scaler, max_phi=self%max_phi, &
                                                    historical_backbone_order=self%historical_backbone_order, ok=ok)
      else
         call logsv_mc_chain_pricer_fixed_randoms(self%chain, p, self%blocks, prices, stderrs, &
                                                  p%get_vol_backbone_etas(self%chain%ttms))
         vols = self%chain%compute_model_ivols_from_chain_data(prices)
      end if
      flat = flatten(vols)
      active = is_finite(self%market_vols) .and. is_finite(self%weights) .and. self%weights /= 0.0_dp
      if (.not. ok .or. any(.not. is_finite(flat) .and. active)) then
         self%invalid = self%invalid + 1
         loss = 1.0e12_dp
         return
      end if
      loss = sum(self%weights*(flat - self%market_vols)**2, mask=active)
      if (.not. is_finite(loss)) then
         self%invalid = self%invalid + 1
         loss = 1.0e12_dp
      end if
   end function logsv_objective_f

   !> martingale and fourth-moment inequality constraints, c(x) >= 0
   function logsv_objective_c(self, x) result(cx)
      class(logsv_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: cx(:)
      type(logsv_params_t) :: p
      real(dp) :: mma, inv, m4
      p = self%parse(x)
      mma = p%kappa2 - p%beta
      inv = p%kappa2 - 2.0_dp*p%beta
      m4 = p%kappa1 + p%kappa2*p%theta - 1.5_dp*p%vartheta2()
      select case (self%constraints_type)
      case (CONSTRAINT_NONE)
         allocate (cx(0))
      case (CONSTRAINT_MMA_MARTINGALE)
         cx = [mma]
      case (CONSTRAINT_INVERSE_MARTINGALE)
         cx = [inv]
      case (CONSTRAINT_MMA_MARTINGALE_MOMENT4)
         cx = [mma, m4]
      case (CONSTRAINT_INVERSE_MARTINGALE_MOMENT4)
         cx = [inv, m4]
      case default
         error stop 'unknown constraints type'
      end select
   end function logsv_objective_c

   !> calibrate LogSV parameters to the chain's mid implied vols by SLSQP.
   !> Defaults follow LogSVPricer.calibrate_model_params_to_chain: vega weights,
   !> PARAMS5, no constraints, analytic engine, bounds params_min/params_max.
   function logsv_calibrate_model_params_to_chain(chain, params0, params_min, params_max, is_vega_weighted, &
                                                  is_unit_ttm_vega, model_calibration_type, constraints_type, &
                                                  calibration_engine, nb_path, nb_steps, seed, vol_scaler, max_phi, &
                                                  historical_backbone_order, verbose, istat, fourier, &
                                                  use_analytic_gradient) result(fitted)
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params0
      type(logsv_params_t), intent(in), optional :: params_min, params_max
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, historical_backbone_order, verbose
      integer, intent(in), optional :: model_calibration_type, constraints_type, calibration_engine
      integer, intent(in), optional :: nb_path, nb_steps, seed, max_phi
      real(dp), intent(in), optional :: vol_scaler
      integer, intent(out), optional :: istat
      type(fourier_settings_t), intent(in), optional :: fourier   !< controlled calibration (Python fourier={})
      logical, intent(in), optional :: use_analytic_gradient
      type(logsv_params_t) :: fitted
      type(logsv_objective_t), target :: obj
      type(logsv_fourier_model_t), target :: fmodel
      type(fourier_calibration_t) :: fcal
      logical :: grad_supported, use_grad, okf
      character(len=:), allocatable :: fmsg
      integer, allocatable :: levels(:)
      type(logsv_params_t) :: pmin, pmax
      type(vec_t), allocatable :: vegas(:), mids(:)
      real(dp), allocatable :: x(:), lb(:), ub(:), atm(:)
      logical :: vw, unit_v, verb
      integer :: i, ist, np_, ns, sd, invalid_before
      real(dp) :: loss
      vw = .true.; unit_v = .false.; verb = .false.
      if (present(is_vega_weighted)) vw = is_vega_weighted
      if (present(is_unit_ttm_vega)) unit_v = is_unit_ttm_vega
      if (present(verbose)) verb = verbose
      pmin = logsv_bound(0.1_dp, 0.1_dp, 0.25_dp, 0.25_dp, -3.0_dp, 0.2_dp)
      pmax = logsv_bound(1.5_dp, 1.5_dp, 10.0_dp, 10.0_dp, 3.0_dp, 3.0_dp)
      if (present(params_min)) pmin = params_min
      if (present(params_max)) pmax = params_max
      obj%chain = chain
      obj%params0 = params0
      if (present(model_calibration_type)) obj%calibration_type = model_calibration_type
      if (present(constraints_type)) obj%constraints_type = constraints_type
      if (present(calibration_engine)) obj%engine = calibration_engine
      if (present(historical_backbone_order)) obj%historical_backbone_order = historical_backbone_order
      ! fixed Fourier grid across iterations from the first ATM slice
      if (present(vol_scaler)) then
         obj%vol_scaler = vol_scaler
         obj%max_phi = 1000
      else
         atm = chain%get_chain_atm_vols()
         obj%vol_scaler = set_vol_scaler(atm(1), chain%ttms(1))
         obj%max_phi = get_phi_grid_size(obj%vol_scaler)
      end if
      if (present(max_phi)) obj%max_phi = max_phi
      mids = chain%get_mid_vols()
      obj%market_vols = flatten(mids)
      if (vw) then
         vegas = chain%get_chain_vegas(unit_v)
         do i = 1, size(vegas)
            vegas(i)%v = vegas(i)%v/sum(vegas(i)%v)
         end do
         obj%weights = flatten(vegas)
      else
         allocate (obj%weights(size(obj%market_vols)))
         obj%weights = 1.0_dp
      end if
      if (obj%calibration_type == LOGSV_PARAMS_WITH_VARSWAP_FIT) &
         obj%varswap_strikes = chain%get_slice_varswap_strikes(floor_with_atm_vols=.true.)
      if (obj%engine == ENGINE_MC) then
         np_ = 100000; ns = 360; sd = 10
         if (present(nb_path)) np_ = nb_path
         if (present(nb_steps)) ns = nb_steps
         if (present(seed)) sd = seed
         obj%blocks = get_randoms_for_chain_valuation(chain%ttms, np_, ns, sd)
      end if
      select case (obj%constraints_type)
      case (CONSTRAINT_NONE)
         obj%n_constraints = 0
      case (CONSTRAINT_MMA_MARTINGALE, CONSTRAINT_INVERSE_MARTINGALE)
         obj%n_constraints = 1
      case default
         obj%n_constraints = 2
      end select
      select case (obj%calibration_type)
      case (LOGSV_PARAMS4)
         x = [params0%sigma0, params0%theta, params0%beta, params0%volvol]
         lb = [pmin%sigma0, pmin%theta, pmin%beta, pmin%volvol]
         ub = [pmax%sigma0, pmax%theta, pmax%beta, pmax%volvol]
      case (LOGSV_PARAMS5)
         x = [params0%sigma0, params0%theta, params0%kappa1, params0%beta, params0%volvol]
         lb = [pmin%sigma0, pmin%theta, pmin%kappa1, pmin%beta, pmin%volvol]
         ub = [pmax%sigma0, pmax%theta, pmax%kappa1, pmax%beta, pmax%volvol]
      case (LOGSV_PARAMS6)
         x = [params0%sigma0, params0%theta, params0%kappa1, params0%kappa2, params0%beta, params0%volvol]
         lb = [pmin%sigma0, pmin%theta, pmin%kappa1, pmin%kappa2, pmin%beta, pmin%volvol]
         ub = [pmax%sigma0, pmax%theta, pmax%kappa1, pmax%kappa2, pmax%beta, pmax%volvol]
      case (LOGSV_PARAMS_WITH_VARSWAP_FIT)
         x = [params0%beta, params0%volvol]
         lb = [pmin%beta, pmin%volvol]
         ub = [pmax%beta, pmax%volvol]
      case default
         error stop 'unknown LogSV calibration type'
      end select
      if (present(fourier)) then
         if (obj%engine /= ENGINE_ANALYTIC) error stop 'controlled LogSV calibration requires the analytic engine'
         if (obj%historical_backbone_order .or. present(vol_scaler) .or. present(max_phi)) &
            error stop 'controlled calibration conflicts with historical_backbone_order, vol_scaler or max_phi'
         grad_supported = obj%calibration_type == LOGSV_PARAMS4 .or. obj%calibration_type == LOGSV_PARAMS5
         use_grad = grad_supported
         if (present(use_analytic_gradient)) use_grad = use_analytic_gradient
         if (use_grad .and. .not. grad_supported) &
            error stop 'use_analytic_gradient requires controlled analytic PARAMS4 or PARAMS5 calibration'
         fmodel%codec = obj
         fmodel%n_constraints = obj%n_constraints
         fmodel%has_jacobian = use_grad
         levels = [1, 2]
         if (obj%calibration_type == LOGSV_PARAMS_WITH_VARSWAP_FIT) allocate (levels(0))
         call fcal%init(chain, obj%market_vols, obj%weights, fourier, fmodel)
         call fcal%fit(x, lb, ub, levels, x, okf, fmsg, use_gradient=use_grad, penalize_trials=.true., &
                       verbose=verb, istat=ist)
         if (present(istat)) then
            istat = ist
            if (.not. okf .and. ist == 0) istat = -1
         end if
         if (.not. okf) then
            write (*, '(a)') 'LogSV controlled calibration failed: '//fmsg
            if (.not. present(istat)) error stop 1
         end if
         fitted = obj%parse(x)
         return
      end if
      if (present(use_analytic_gradient)) then
         if (use_analytic_gradient) &
            error stop 'use_analytic_gradient requires controlled analytic PARAMS4 or PARAMS5 calibration'
      end if
      call minimize_slsqp(obj, x, lb, ub, ist, verbose=verb)
      if (present(istat)) then
         istat = ist
      else if (ist /= 0) then
         write (*, '(a,i0)') 'warning: LogSV calibration: SLSQP exit mode ', ist
      end if
      ! final numerical validation of the fitted vector
      invalid_before = obj%invalid
      loss = obj%f(x)
      if (obj%invalid /= invalid_before) error stop 'LogSV final calibration failed numerical validation'
      if (obj%invalid > 0 .and. verb) write (*, '(a,i0,a,i0,a)') 'LogSV calibration rejected ', obj%invalid, &
         ' of ', obj%n_evals, ' objective evaluations'
      if (verb) write (*, '(a,es14.6)') 'final weighted squared IV error = ', loss
      fitted = obj%parse(x)
   contains
      pure function logsv_bound(s0, th, k1, k2, b, vv) result(p)
         real(dp), intent(in) :: s0, th, k1, k2, b, vv
         type(logsv_params_t) :: p
         p%sigma0 = s0; p%theta = th; p%kappa1 = k1; p%kappa2 = k2; p%beta = b; p%volvol = vv
      end function logsv_bound
   end function logsv_calibrate_model_params_to_chain

end module svm_logsv_pricer
