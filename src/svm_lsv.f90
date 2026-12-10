!> Markovian local-stochastic volatility (LSV) on top of the LogSV dynamics:
!>
!>    dx     = -0.5 (eta(t) L(t,x) sigma)^2 dt + eta(t) L(t,x) sigma dW0 + jump terms,
!>    dsigma = (kappa1 + kappa2 sigma)(theta - sigma) dt + beta sigma dW0 + volvol sigma dW1,
!>
!> with x = log(S/F) under the money-market measure, a bounded leverage surface L on
!> right-ended maturity buckets, a deterministic vol backbone eta and an optional
!> compensated Poisson jump of fixed size in x.
!>
!> * leverage_surface_t, lsv_model_t (models/lsv/model.py: LeverageSurface, LSVModel,
!>   FixedLogForwardJump);
!> * lsv_advance: forward ADI propagation through the leverage and backbone buckets
!>   (models/lsv/propagation.py: _advance_lsv, _interval_time_grid);
!> * lsv_simulate_paths and lsv_mc_price_chain: log-Euler Monte Carlo paths and vanilla
!>   prices with pair-aware standard errors (models/lsv/simulation.py: LSVMonteCarloEngine;
!>   pricers/lsv_mc_pricer.py: LSVMonteCarloPricer). Python draws from numpy's PCG64
!>   generator; this port uses the Mersenne Twister of svm_random, so the paths are
!>   statistically, not bitwise, equivalent.
!>
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_lsv
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, linspace, interp1, searchsorted_left, union_sorted, ncdf_exact
   use svm_logsv_params, only: logsv_params_t
   use svm_option_chain, only: option_chain_t
   use svm_random, only: rng_t
   use svm_pde_grids, only: grid1d_t, tensor_grid2d_t
   use svm_pde_1d, only: PDE_FORWARD, pair_natural
   use svm_pde_2d, only: pde2d_coefficients_t, static_provider_2d_t, boundary_set_2d_t, pde2d_adi_solver_t, &
                         pde_solution_2d_t, pde_diagnostics_2d_t, finalize_coefficients_2d
   use svm_pde_jumps, only: fixed_log_forward_jump_t => fixed_x_jump_t, expm1_exact
   implicit none
   private

   public :: fixed_log_forward_jump_t

   !> behavior outside the leverage grid in x
   integer, parameter, public :: LEVERAGE_CLAMP = 1, LEVERAGE_RAISE = 2

   !> positive leverage values(i_time, i_space) on inclusive maturity buckets: row i applies
   !> through times(i), the last row beyond it; linear in x with constant extrapolation
   type, public :: leverage_surface_t
      real(dp), allocatable :: times(:), values(:, :)
      type(grid1d_t) :: grid
      real(dp) :: leverage_floor = 0.01_dp, leverage_cap = 3.0_dp
      integer :: extrapolation = LEVERAGE_CLAMP
   contains
      procedure :: is_time_dependent => ls_is_time_dependent
      procedure :: bucket => ls_bucket
      procedure :: evaluate => ls_evaluate
   end type leverage_surface_t

   !> LogSV with return diffusion eta(t) L(t,x) sigma and ordinary money-market settlement.
   !> Build with new_lsv_model, which detaches the backbone of the parameters.
   type, public :: lsv_model_t
      type(logsv_params_t) :: params                 !< dynamics without a backbone
      logical :: has_surface = .false.
      type(leverage_surface_t) :: surface
      real(dp), allocatable :: backbone_times(:), backbone_scales(:)
      logical :: has_jump = .false.
      type(fixed_log_forward_jump_t) :: jump
   contains
      procedure :: time_knots => lsv_time_knots
      procedure :: is_time_dependent => lsv_is_time_dependent
      procedure :: volatility_scale => lsv_volatility_scale
      procedure :: max_return_loading => lsv_max_return_loading
      procedure :: validate_mma => lsv_validate_mma
      procedure :: return_loading => lsv_return_loading
      procedure :: active_jump => lsv_active_jump
      procedure :: continuous_coefficients => lsv_continuous_coefficients
   end type lsv_model_t

   !> LSVMonteCarloConfig
   type, public :: lsv_mc_config_t
      integer :: paths = 100000
      integer :: steps_per_year = 360
      integer :: seed = 10
      logical :: antithetic = .true.
   end type lsv_mc_config_t

   !> simulated states at the observation dates: arrays are (paths, n_times)
   type, public :: lsv_paths_t
      real(dp), allocatable :: observation_times(:)
      real(dp), allocatable :: assets(:, :)            !< spot0 * exp(log return)
      real(dp), allocatable :: log_returns(:, :), sigma(:, :), quadratic_variance(:, :)
      integer, allocatable :: jump_count(:, :)
      integer, allocatable :: interval_step_counts(:)
      real(dp) :: expected_shock_correlation = 0.0_dp, diffusion_shock_correlation = 0.0_dp
   end type lsv_paths_t

   !> LSVMonteCarloExpiry
   type, public :: lsv_mc_expiry_t
      real(dp) :: maturity = 0.0_dp, forward_mean = 0.0_dp, forward_standard_error = 0.0_dp
      real(dp), allocatable :: price_lower(:), price_upper(:)
   end type lsv_mc_expiry_t

   !> LSVMonteCarloResult
   type, public :: lsv_mc_result_t
      type(vec_t), allocatable :: prices(:), standard_errors(:), implied_vols(:)
      type(lsv_mc_expiry_t), allocatable :: expiries(:)
      type(lsv_paths_t) :: paths
   end type lsv_mc_result_t

   public :: new_leverage_surface, new_lsv_model, jump_compensator, lsv_coefficients
   public :: interval_time_grid, unique_sorted, lsv_advance, lsv_simulate_paths, lsv_mc_price_chain

contains

   ! ---------------------------------------------------------------- leverage surface

   function new_leverage_surface(times, grid, values, leverage_floor, leverage_cap, extrapolation) result(s)
      real(dp), intent(in) :: times(:), values(:, :)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in), optional :: leverage_floor, leverage_cap
      integer, intent(in), optional :: extrapolation
      type(leverage_surface_t) :: s
      integer :: n
      n = size(times)
      if (n == 0) error stop 'leverage times must be non-negative and strictly increasing'
      if (any(times < 0.0_dp) .or. any(times(2:) - times(:n - 1) <= 0.0_dp) .or. .not. all(is_finite(times))) &
         error stop 'leverage times must be non-negative and strictly increasing'
      if (size(values, 1) /= n .or. size(values, 2) /= size(grid%nodes)) &
         error stop 'leverage values must have shape (n_times, n_space)'
      if (present(leverage_floor)) s%leverage_floor = leverage_floor
      if (present(leverage_cap)) s%leverage_cap = leverage_cap
      if (present(extrapolation)) s%extrapolation = extrapolation
      if (.not. is_finite(s%leverage_floor) .or. s%leverage_floor <= 0.0_dp) &
         error stop 'leverage_floor must be finite and positive'
      if (.not. is_finite(s%leverage_cap) .or. s%leverage_cap <= s%leverage_floor) &
         error stop 'leverage_cap must be finite and greater than leverage_floor'
      if (.not. all(is_finite(values))) error stop 'leverage values must be finite'
      if (any(values < s%leverage_floor) .or. any(values > s%leverage_cap)) &
         error stop 'leverage values must lie within configured bounds'
      if (s%extrapolation /= LEVERAGE_CLAMP .and. s%extrapolation /= LEVERAGE_RAISE) &
         error stop 'extrapolation must be LEVERAGE_CLAMP or LEVERAGE_RAISE'
      s%times = times
      s%grid = grid
      s%values = values
   end function new_leverage_surface

   pure logical function ls_is_time_dependent(self)
      class(leverage_surface_t), intent(in) :: self
      ls_is_time_dependent = size(self%times) > 1
   end function ls_is_time_dependent

   !> first bucket ending at or after time, the last one beyond the final date
   pure integer function ls_bucket(self, time) result(i)
      class(leverage_surface_t), intent(in) :: self
      real(dp), intent(in) :: time
      i = min(searchsorted_left(self%times, time), size(self%times))
   end function ls_bucket

   function ls_evaluate(self, time, points) result(v)
      class(leverage_surface_t), intent(in) :: self
      real(dp), intent(in) :: time, points(:)
      real(dp) :: v(size(points))
      integer :: i, k, n
      if (.not. is_finite(time) .or. time < 0.0_dp) error stop 'evaluation time must be finite and non-negative'
      if (.not. all(is_finite(points))) error stop 'leverage coordinates must be finite'
      n = size(self%grid%nodes)
      if (self%extrapolation == LEVERAGE_RAISE) then
         if (any(points < self%grid%nodes(1) .or. points > self%grid%nodes(n))) &
            error stop 'coordinates are outside the leverage grid'
      end if
      i = self%bucket(time)
      do k = 1, size(points)
         v(k) = interp1(points(k), self%grid%nodes, self%values(i, :))
      end do
   end function ls_evaluate

   ! ---------------------------------------------------------------- model

   !> drift offset -lambda (exp(J) - 1) preserving the expected forward
   pure real(dp) function jump_compensator(jump) result(c)
      type(fixed_log_forward_jump_t), intent(in) :: jump
      c = 0.0_dp
      if (jump%intensity /= 0.0_dp) c = -jump%intensity*expm1_exact(jump%jump_size)
   end function jump_compensator

   !> LSVModel.from_params: snapshot the dynamics and detach the vol backbone as eta knots.
   !> Without a surface the leverage is one.
   function new_lsv_model(params, surface, jump) result(m)
      type(logsv_params_t), intent(in) :: params
      type(leverage_surface_t), intent(in), optional :: surface
      type(fixed_log_forward_jump_t), intent(in), optional :: jump
      type(lsv_model_t) :: m
      integer :: n
      if (.not. (is_finite(params%sigma0) .and. is_finite(params%theta) .and. is_finite(params%kappa1) .and. &
                 is_finite(params%kappa2) .and. is_finite(params%beta) .and. is_finite(params%volvol))) &
         error stop 'LSV parameters must be finite'
      if (params%sigma0 <= 0.0_dp .or. params%theta <= 0.0_dp) error stop 'sigma0 and theta must be positive'
      if (params%kappa1 < 0.0_dp .or. params%kappa2 < 0.0_dp .or. params%volvol < 0.0_dp) &
         error stop 'kappa1, kappa2 and volvol must be non-negative'
      m%params%sigma0 = params%sigma0
      m%params%theta = params%theta
      m%params%kappa1 = params%kappa1
      m%params%kappa2 = params%kappa2
      m%params%beta = params%beta
      m%params%volvol = params%volvol
      if (params%has_backbone()) then
         n = size(params%backbone_ttms)
         if (n == 0) error stop 'volatility backbone must contain at least one knot'
         if (size(params%backbone_etas) /= n) error stop 'backbone times and scales must be aligned'
         if (any(params%backbone_ttms < 0.0_dp) .or. any(params%backbone_ttms(2:) - params%backbone_ttms(:n - 1) <= 0.0_dp)) &
            error stop 'backbone times must be finite, nonnegative and increasing'
         if (any(params%backbone_etas <= 0.0_dp) .or. .not. all(is_finite(params%backbone_etas))) &
            error stop 'backbone scales must be finite and positive'
         m%backbone_times = params%backbone_ttms
         m%backbone_scales = params%backbone_etas
      else
         allocate (m%backbone_times(0), m%backbone_scales(0))
      end if
      if (present(surface)) then
         m%has_surface = .true.
         m%surface = surface
      end if
      if (present(jump)) then
         if (.not. is_finite(jump%intensity) .or. jump%intensity < 0.0_dp) &
            error stop 'jump intensity must be finite and nonnegative'
         if (.not. is_finite(jump%jump_size)) error stop 'jump_size must be finite'
         if (.not. is_finite(jump_compensator(jump))) error stop 'log-forward jump compensator must be finite'
         m%has_jump = .true.
         m%jump = jump
      end if
   end function new_lsv_model

   !> union of the leverage and backbone bucket ends
   function lsv_time_knots(self) result(knots)
      class(lsv_model_t), intent(in) :: self
      real(dp), allocatable :: knots(:)
      if (self%has_surface) then
         knots = union_sorted(self%backbone_times, self%surface%times)
      else
         knots = union_sorted(self%backbone_times, [real(dp) ::])
      end if
   end function lsv_time_knots

   pure logical function lsv_is_time_dependent(self)
      class(lsv_model_t), intent(in) :: self
      lsv_is_time_dependent = size(self%backbone_times) > 1
      if (self%has_surface) lsv_is_time_dependent = lsv_is_time_dependent .or. size(self%surface%times) > 1
   end function lsv_is_time_dependent

   !> backbone loading eta at calendar time (one without a backbone)
   real(dp) function lsv_volatility_scale(self, time) result(eta)
      class(lsv_model_t), intent(in) :: self
      real(dp), intent(in) :: time
      integer :: n
      if (.not. is_finite(time) .or. time < 0.0_dp) error stop 'time must be finite and nonnegative'
      eta = 1.0_dp
      n = size(self%backbone_times)
      if (n == 0) return
      eta = self%backbone_scales(min(searchsorted_left(self%backbone_times, time), n))
   end function lsv_volatility_scale

   !> maximum of eta L across the full leverage row at one date
   real(dp) function lsv_max_return_loading(self, time) result(m)
      class(lsv_model_t), intent(in) :: self
      real(dp), intent(in) :: time
      m = self%volatility_scale(time)
      if (self%has_surface) m = m*maxval(self%surface%values(self%surface%bucket(time), :))
   end function lsv_max_return_loading

   !> sufficient martingale bound kappa2 >= beta eta L across the active leverage row
   subroutine lsv_validate_mma(self, time)
      class(lsv_model_t), intent(in) :: self
      real(dp), intent(in) :: time
      if (self%params%beta > 0.0_dp .and. self%params%kappa2 < self%params%beta*self%max_return_loading(time)) &
         error stop 'LSV pricing requires kappa2 >= beta * eta * L over the leverage row'
   end subroutine lsv_validate_mma

   !> return loading eta(t) L(t, x) at the given points
   function lsv_return_loading(self, time, x) result(loading)
      class(lsv_model_t), intent(in) :: self
      real(dp), intent(in) :: time, x(:)
      real(dp) :: loading(size(x))
      real(dp) :: eta
      eta = self%volatility_scale(time)
      if (self%has_surface) then
         loading = eta*self%surface%evaluate(time, x)
      else
         loading = eta
      end if
   end function lsv_return_loading

   !> whether the fixed jump changes the law
   pure logical function lsv_active_jump(self)
      class(lsv_model_t), intent(in) :: self
      lsv_active_jump = .false.
      if (self%has_jump) lsv_active_jump = self%jump%intensity > 0.0_dp .and. self%jump%jump_size /= 0.0_dp
   end function lsv_active_jump

   !> money-market LogSV generator with return loading eta(x) on the (x, sigma) grid
   !> (_mma_coefficients with a loading per x node)
   function lsv_coefficients(params, grid, loading) result(c)
      type(logsv_params_t), intent(in) :: params
      type(tensor_grid2d_t), intent(in) :: grid
      real(dp), intent(in) :: loading(:)
      type(pde2d_coefficients_t) :: c
      real(dp), allocatable :: sigma(:, :), variance(:, :), eta(:, :)
      integer :: nx, ny
      nx = grid%nx(); ny = grid%ny()
      if (any(params%kappa2 < loading*params%beta)) error stop 'Q_MMA requires kappa2 >= eta * beta on every interval'
      if (.not. all(is_finite(loading)) .or. any(loading <= 0.0_dp)) &
         error stop 'the return volatility loading must be finite and positive'
      if (grid%y%nodes(1) < 0.0_dp) error stop 'volatility nodes must be nonnegative'
      sigma = grid%y_mesh()
      variance = sigma**2
      eta = spread(loading, 2, ny)
      c%variance_x = 0.5_dp*eta**2*variance
      c%drift_x = -c%variance_x
      c%variance_y = 0.5_dp*params%vartheta2()*variance
      c%drift_y = (params%kappa1 + params%kappa2*sigma)*(params%theta - sigma)
      c%covariance_xy = eta*params%beta*variance
      allocate (c%discount(nx, ny))
      c%discount = 0.0_dp
      call finalize_coefficients_2d(c)
   end function lsv_coefficients

   !> local part of the LSV generator at one date, including the jump drift compensation
   function lsv_continuous_coefficients(self, time, grid) result(c)
      class(lsv_model_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(tensor_grid2d_t), intent(in) :: grid
      type(pde2d_coefficients_t) :: c
      real(dp) :: comp
      call self%validate_mma(time)
      c = lsv_coefficients(self%params, grid, self%return_loading(time, grid%x%nodes))
      if (self%has_jump) then
         comp = jump_compensator(self%jump)
         if (comp /= 0.0_dp) c%drift_x = c%drift_x + comp
      end if
   end function lsv_continuous_coefficients

   ! ---------------------------------------------------------------- propagation

   !> sorted values with duplicates removed (numpy.unique of a sorted vector)
   function unique_sorted(x) result(u)
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: u(:)
      integer :: i
      u = x(1:1)
      do i = 2, size(x)
         if (x(i) /= u(size(u))) u = [u, x(i)]
      end do
   end function unique_sorted

   !> time grid of one interval: quadratic from the initial point mass, else uniform
   function interval_time_grid(start, end, steps, quadratic_start) result(times)
      real(dp), intent(in) :: start, end
      integer, intent(in) :: steps
      logical, intent(in) :: quadratic_start
      real(dp), allocatable :: times(:)
      if (quadratic_start .and. start == 0.0_dp) then
         times = end*linspace(0.0_dp, 1.0_dp, steps + 1)**2
      else
         times = linspace(start, end, steps + 1)
      end if
      times = unique_sorted(times)
   end function interval_time_grid

   !> advance a log-forward density from time to end, freezing the generator on each
   !> right-ended leverage or backbone bucket; steps per bucket; diagnostics are appended
   subroutine lsv_advance(model, grid, solver, time, values, end, steps, quadratic_start, diagnostics)
      type(lsv_model_t), intent(in) :: model
      type(tensor_grid2d_t), intent(in) :: grid
      type(pde2d_adi_solver_t), intent(in) :: solver
      real(dp), intent(inout) :: time
      real(dp), intent(inout) :: values(:, :)
      real(dp), intent(in) :: end
      integer, intent(in) :: steps
      logical, intent(in) :: quadratic_start
      type(pde_diagnostics_2d_t), allocatable, intent(inout) :: diagnostics(:)
      type(boundary_set_2d_t) :: bounds
      type(static_provider_2d_t) :: fixed
      type(pde_solution_2d_t) :: law
      real(dp), allocatable :: knots(:), ends(:)
      integer :: k, offset
      bounds%x = pair_natural()
      bounds%y = pair_natural()
      knots = model%time_knots()
      ends = [pack(knots, time < knots .and. knots < end), end]
      if (.not. allocated(diagnostics)) allocate (diagnostics(0))
      do k = 1, size(ends)
         fixed%coefficients = model%continuous_coefficients(ends(k), grid)
         fixed%is_time_dependent = .false.
         if (model%has_jump) then
            law = solver%solve(grid, fixed, bounds, PDE_FORWARD, interval_time_grid(time, ends(k), steps, quadratic_start), &
                               values, forward_x_jump=model%jump)
         else
            law = solver%solve(grid, fixed, bounds, PDE_FORWARD, interval_time_grid(time, ends(k), steps, quadratic_start), &
                               values)
         end if
         offset = size(diagnostics)
         call renumber(law%diagnostics, offset)
         diagnostics = [diagnostics, law%diagnostics]
         values = law%values
         time = ends(k)
      end do
   contains
      subroutine renumber(d, first)
         type(pde_diagnostics_2d_t), intent(inout) :: d(:)
         integer, intent(in) :: first
         integer :: i
         do i = 1, size(d)
            d(i)%step_index = first + i - 1
         end do
      end subroutine renumber
   end subroutine lsv_advance

   ! ---------------------------------------------------------------- Monte Carlo

   !> one factor of standard normals, with antithetic partners in the second half
   subroutine draw_normals(rng, z, antithetic)
      type(rng_t), intent(inout) :: rng
      real(dp), intent(out) :: z(:)
      logical, intent(in) :: antithetic
      integer :: i, half
      if (antithetic) then
         half = size(z)/2
         do i = 1, half
            z(i) = rng%normal()
         end do
         z(half + 1:) = -z(1:half)
      else
         do i = 1, size(z)
            z(i) = rng%normal()
         end do
      end if
   end subroutine draw_normals

   !> Poisson(mean) draw by sequential inversion (small means per time step)
   integer function poisson_draw(rng, mean) result(k)
      type(rng_t), intent(inout) :: rng
      real(dp), intent(in) :: mean
      real(dp) :: u, p, cdf
      k = 0
      if (mean <= 0.0_dp) return
      u = rng%uniform()
      p = exp(-mean)
      cdf = p
      do while (u > cdf .and. p > 0.0_dp)
         k = k + 1
         p = p*mean/real(k, dp)
         cdf = cdf + p
      end do
   end function poisson_draw

   !> LSVMonteCarloEngine.simulate_paths: zero-drift assets and states at observation_times
   !> (beginning at zero) under the money-market measure, by the log-Euler scheme with
   !> observations, leverage maturities and backbone knots partitioning the steps.
   !> rng: optional generator (default: seeded with config%seed)
   function lsv_simulate_paths(model, observation_times, spot0, config, rng) result(res)
      type(lsv_model_t), intent(in) :: model
      real(dp), intent(in) :: observation_times(:)
      real(dp), intent(in), optional :: spot0
      type(lsv_mc_config_t), intent(in), optional :: config
      type(rng_t), intent(inout), optional, target :: rng
      type(lsv_paths_t) :: res
      type(lsv_mc_config_t) :: cfg
      type(rng_t), target :: own
      type(rng_t), pointer :: g
      real(dp), allocatable :: x(:), sigma(:), log_sigma(:), qvar(:), next_sigma(:), loading(:)
      real(dp), allocatable :: normal(:), orthogonal(:), shock(:), knots(:), ends(:)
      integer, allocatable :: counts(:)
      real(dp) :: s0, start, dt, sqrt_dt, vartheta2, vartheta, comp, sum_x, sum_y, sum_x2, sum_y2, sum_xy
      real(dp) :: n, denominator
      integer :: nt, np, i, k, step, steps, total, j, events
      if (present(config)) cfg = config
      s0 = 1.0_dp
      if (present(spot0)) s0 = spot0
      if (.not. is_finite(s0) .or. s0 <= 0.0_dp) error stop 'spot0 must be finite and positive'
      if (cfg%paths < 1 .or. cfg%steps_per_year < 1) error stop 'paths and steps_per_year must be positive'
      if (cfg%seed < 0) error stop 'seed must be a nonnegative integer'
      if (cfg%antithetic .and. mod(cfg%paths, 2) /= 0) error stop 'antithetic draws require an even number of paths'
      nt = size(observation_times)
      if (nt < 2) error stop 'observation_times must have at least two entries'
      if (observation_times(1) /= 0.0_dp) error stop 'observation_times must begin exactly at zero'
      if (any(observation_times(2:) <= observation_times(:nt - 1))) error stop 'observation_times must be strictly increasing'
      if (present(rng)) then
         g => rng
      else
         call own%seed(cfg%seed)
         g => own
      end if
      np = cfg%paths
      associate (p => model%params)
         knots = model%time_knots()
         allocate (x(np), qvar(np), counts(np), normal(np), orthogonal(np), shock(np))
         x = 0.0_dp
         qvar = 0.0_dp
         counts = 0
         sigma = [(p%sigma0, i = 1, np)]
         log_sigma = [(log(p%sigma0), i = 1, np)]
         res%observation_times = observation_times
         allocate (res%log_returns(np, nt), res%sigma(np, nt), res%quadratic_variance(np, nt), res%jump_count(np, nt))
         allocate (res%interval_step_counts(nt - 1))
         res%log_returns(:, 1) = x
         res%sigma(:, 1) = sigma
         res%quadratic_variance(:, 1) = qvar
         res%jump_count(:, 1) = counts
         vartheta2 = p%beta**2 + p%volvol**2
         vartheta = sqrt(vartheta2)
         comp = 0.0_dp
         if (model%has_jump) comp = jump_compensator(model%jump)
         sum_x = 0.0_dp; sum_y = 0.0_dp; sum_x2 = 0.0_dp; sum_y2 = 0.0_dp; sum_xy = 0.0_dp
         do i = 2, nt
            start = observation_times(i - 1)
            total = 0
            ends = [pack(knots, start < knots .and. knots < observation_times(i)), observation_times(i)]
            do k = 1, size(ends)
               call model%validate_mma(ends(k))
               steps = max(1, ceiling((ends(k) - start)*real(cfg%steps_per_year, dp)))
               dt = (ends(k) - start)/real(steps, dp)
               sqrt_dt = sqrt(dt)
               do step = 1, steps
                  loading = model%return_loading(ends(k), x)
                  call draw_normals(g, normal, cfg%antithetic)
                  call draw_normals(g, orthogonal, cfg%antithetic)
                  x = x - 0.5_dp*(loading*sigma)**2*dt + loading*sigma*sqrt_dt*normal
                  log_sigma = log_sigma + (p%kappa1*p%theta/sigma - p%kappa1 + p%kappa2*(p%theta - sigma) &
                                           - 0.5_dp*vartheta2)*dt + p%beta*sqrt_dt*normal + p%volvol*sqrt_dt*orthogonal
                  next_sigma = exp(log_sigma)
                  if (any(next_sigma == 0.0_dp)) error stop 'LSV volatility underflowed to zero'
                  if (.not. all(is_finite(x)) .or. .not. all(is_finite(next_sigma))) &
                     error stop 'LSV simulation overflowed'
                  qvar = qvar + 0.5_dp*loading**2*(sigma**2 + next_sigma**2)*dt
                  sigma = next_sigma
                  if (model%has_jump) then
                     if (model%jump%intensity > 0.0_dp) then
                        do j = 1, np
                           events = poisson_draw(g, model%jump%intensity*dt)
                           x(j) = x(j) + comp*dt + model%jump%jump_size*real(events, dp)
                           counts(j) = counts(j) + events
                        end do
                     end if
                  end if
                  if (vartheta > 0.0_dp) then
                     shock = (p%beta*normal + p%volvol*orthogonal)/vartheta
                     sum_x = sum_x + sum(normal)
                     sum_y = sum_y + sum(shock)
                     sum_x2 = sum_x2 + dot_product(normal, normal)
                     sum_y2 = sum_y2 + dot_product(shock, shock)
                     sum_xy = sum_xy + dot_product(normal, shock)
                  end if
               end do
               total = total + steps
               start = ends(k)
            end do
            res%interval_step_counts(i - 1) = total
            res%log_returns(:, i) = x
            res%sigma(:, i) = sigma
            res%quadratic_variance(:, i) = qvar
            res%jump_count(:, i) = counts
         end do
         res%expected_shock_correlation = ieee_nan()
         if (vartheta > 0.0_dp) res%expected_shock_correlation = p%beta/vartheta
         res%diffusion_shock_correlation = ieee_nan()
         n = real(sum(res%interval_step_counts), dp)*real(np, dp)
         if (vartheta > 0.0_dp .and. n > 1.0_dp) then
            denominator = sqrt(max(0.0_dp, sum_x2 - sum_x**2/n)*max(0.0_dp, sum_y2 - sum_y**2/n))
            if (denominator > 0.0_dp) res%diffusion_shock_correlation = &
               min(1.0_dp, max(-1.0_dp, (sum_xy - sum_x*sum_y/n)/denominator))
         end if
      end associate
      res%assets = s0*exp(res%log_returns)
      if (any(res%assets == 0.0_dp)) error stop 'LSV asset level underflowed to zero'
   end function lsv_simulate_paths

   real(dp) function ieee_nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      ieee_nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function ieee_nan

   !> mean and sample standard error, from pair means under antithetic sampling
   subroutine estimate(samples, antithetic, mean, error)
      real(dp), intent(in) :: samples(:)
      logical, intent(in) :: antithetic
      real(dp), intent(out) :: mean, error
      real(dp), allocatable :: v(:)
      integer :: half, n
      if (antithetic) then
         half = size(samples)/2
         v = 0.5_dp*samples(:half) + 0.5_dp*samples(half + 1:2*half)
      else
         v = samples
      end if
      n = size(v)
      if (n < 2) error stop 'at least two independent groups are required'
      mean = sum(v)/real(n, dp)
      error = sqrt(sum((v - mean)**2)/real(n - 1, dp)/real(n, dp))
   end subroutine estimate

   !> standard normal quantile by bisection of the exact CDF
   real(dp) function normal_quantile(p) result(z)
      real(dp), intent(in) :: p
      real(dp) :: lo, hi
      integer :: it
      lo = -40.0_dp; hi = 40.0_dp
      do it = 1, 200
         z = 0.5_dp*(lo + hi)
         if (ncdf_exact(z) < p) then
            lo = z
         else
            hi = z
         end if
         if (hi - lo <= 4.0_dp*epsilon(1.0_dp)*max(1.0_dp, abs(z))) exit
      end do
      z = 0.5_dp*(lo + hi)
   end function normal_quantile

   !> LSVMonteCarloPricer: European calls and puts on one common set of money-market paths,
   !> with pair-aware standard errors and confidence bounds; invert also returns Black IVs
   function lsv_mc_price_chain(chain, model, config, confidence_level, invert, rng) result(res)
      type(option_chain_t), intent(in) :: chain
      type(lsv_model_t), intent(in) :: model
      type(lsv_mc_config_t), intent(in), optional :: config
      real(dp), intent(in), optional :: confidence_level
      logical, intent(in), optional :: invert
      type(rng_t), intent(inout), optional :: rng
      type(lsv_mc_result_t) :: res
      type(lsv_mc_config_t) :: cfg
      real(dp) :: level, quantile, f, d, m, e
      real(dp), allocatable :: underlying(:), payoff(:), pv(:), se(:)
      integer :: i, j, n
      if (present(config)) cfg = config
      level = 0.95_dp
      if (present(confidence_level)) level = confidence_level
      if (.not. (level > 0.0_dp .and. level < 1.0_dp)) error stop 'confidence_level must lie strictly between zero and one'
      do i = 1, size(chain%ttms)
         if (any(chain%optiontypes_ttms(i)%v /= 'C' .and. chain%optiontypes_ttms(i)%v /= 'P')) &
            error stop 'LSVMonteCarloPricer supports only ordinary C and P contracts'
      end do
      if (cfg%antithetic) then
         if (cfg%paths < 4) error stop 'pricing requires at least two independent paths or antithetic pairs'
      else
         if (cfg%paths < 2) error stop 'pricing requires at least two independent paths or antithetic pairs'
      end if
      quantile = -normal_quantile(0.5_dp*(1.0_dp - level))
      res%paths = lsv_simulate_paths(model, [0.0_dp, chain%ttms], config=cfg, rng=rng)
      n = size(chain%ttms)
      allocate (res%prices(n), res%standard_errors(n), res%expiries(n))
      do i = 1, n
         f = chain%forwards(i)
         d = chain%discfactors(i)
         underlying = f*res%paths%assets(:, i + 1)
         allocate (pv(size(chain%strikes_ttms(i)%v)), se(size(chain%strikes_ttms(i)%v)))
         do j = 1, size(pv)
            if (chain%optiontypes_ttms(i)%v(j) == 'C') then
               payoff = max(underlying - chain%strikes_ttms(i)%v(j), 0.0_dp)
            else
               payoff = max(chain%strikes_ttms(i)%v(j) - underlying, 0.0_dp)
            end if
            call estimate(payoff, cfg%antithetic, m, e)
            pv(j) = d*m
            se(j) = d*e
         end do
         call estimate(underlying, cfg%antithetic, m, e)
         res%expiries(i)%maturity = chain%ttms(i)
         res%expiries(i)%price_lower = pv - quantile*se
         res%expiries(i)%price_upper = pv + quantile*se
         res%expiries(i)%forward_mean = m
         res%expiries(i)%forward_standard_error = e
         call move_alloc(pv, res%prices(i)%v)
         call move_alloc(se, res%standard_errors(i)%v)
      end do
      if (present(invert)) then
         if (.not. invert) return
      end if
      res%implied_vols = chain%compute_model_ivols_from_chain_data(res%prices)
   end function lsv_mc_price_chain

end module svm_lsv
