!> Forward-density PDE pricers of European calls and puts:
!>
!> * LogSV: one forward ADI solve of the joint law of (log(S/F), sigma) under the
!>   money-market measure per chain, with payoffs projected at the quoted expiries
!>   (pricers/logsv_pde_pricer.py, LogSvPdePricer; models/logsv/coefficients.py).
!> * Local volatility: a deterministic local-volatility surface on a grid in log-forward
!>   or level coordinates, propagated by the 1-D theta scheme with implicit Euler
!>   start-up half steps (pricers/local_vol_pde_pricer.py, models/lsv/local_vol.py).
!>
!> * Parametric local-volatility formulas in log moneyness (models/lsv/local_vol.py:
!>   ParametricLocalVolFormula, LocalVolSurface.from_parametric_slices).
!>
!> The LogSV pricer also takes an lsv_model_t (svm_lsv): leverage surfaces, vol backbones and
!> fixed log-forward jumps, propagated bucket by bucket. A LogSV vol backbone must be
!> passed through new_lsv_model, as in Python.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_pricers
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, linspace, searchsorted_left, union_sorted
   use svm_option_chain, only: option_chain_t
   use svm_logsv_params, only: logsv_params_t
   use svm_pde_grids, only: grid1d_t, tensor_grid2d_t, boundary_mass_1d_t, boundary_mass_2d_t, new_grid1d, &
                            grid1d_concentrated, new_tensor_grid2d
   use svm_pde_1d, only: PDE_FORWARD, pde1d_coefficients_t, coefficient_provider_1d_t, static_provider_1d_t, &
                         pde1d_solver_t, pde_solution_1d_t, pde_diagnostics_t, pair_natural, boundary_pair_t
   use svm_pde_2d, only: pde2d_coefficients_t, coefficient_provider_2d_t, boundary_set_2d_t, adi_config_t, &
                         pde2d_adi_solver_t, pde_solution_2d_t, pde_diagnostics_2d_t, finalize_coefficients_2d
   use svm_pde_jumps, only: poisson_isf
   use svm_lsv, only: lsv_model_t, fixed_log_forward_jump_t, jump_compensator, interval_time_grid, lsv_advance, &
                      unique_sorted
   implicit none
   private

   !> coordinates of a local-volatility law
   integer, parameter, public :: COORD_LOG_FORWARD = 1, COORD_LEVEL = 2

   !> parametric local-volatility families; parameters are (atm) for FLAT, (scale, skew) for
   !> SKEW, (atm, smile) for SMILE, (scale, skew, smile) for PRODUCT and
   !> (atm, skew, smile, put_wing, call_wing) for WING
   integer, parameter, public :: LV_FLAT = 1, LV_SKEW = 2, LV_SMILE = 3, LV_PRODUCT = 4, LV_WING = 5

   !> ParametricLocalVolFormula: local volatility of log moneyness; weight shapes the skew factor
   type, public :: parametric_local_vol_t
      integer :: family = LV_FLAT
      real(dp), allocatable :: parameters(:)
      real(dp) :: weight = 0.2_dp
   contains
      procedure :: raw_evaluate => plv_raw_evaluate
      procedure :: evaluate => plv_evaluate
      procedure :: half_variance => plv_half_variance
   end type parametric_local_vol_t

   !> undiscounted LogSV generator of (log(S/F), sigma) under the money-market measure
   !> (LogSvPdeCoefficients), or with eta loading and either measure (LogSvCoefficientProvider)
   type, extends(coefficient_provider_2d_t), public :: logsv_pde_coefficients_t
      type(logsv_params_t) :: params
      logical :: is_spot_measure = .true.
      logical :: use_backbone = .false.
   contains
      procedure :: evaluate => logsv_coefficients_evaluate
   end type logsv_pde_coefficients_t

   !> expiry diagnostics under the undiscounted law
   type, public :: pde_expiry_t
      real(dp) :: ttm = 0.0_dp, mass = 0.0_dp, normalized_forward = 0.0_dp
      real(dp) :: negative_mass = 0.0_dp, max_parity_error = 0.0_dp
   end type pde_expiry_t

   type, public :: logsv_pde_result_t
      type(vec_t), allocatable :: prices(:), implied_vols(:)
      type(pde_expiry_t), allocatable :: expiries(:)
      type(boundary_mass_2d_t), allocatable :: boundary_mass(:)
      type(pde_diagnostics_2d_t), allocatable :: steps(:)
   contains
      procedure :: peak_negative_mass => logsv_peak_negative
   end type logsv_pde_result_t

   !> LogSvPdePricer: one forward ADI solve per chain. Without a grid the default mesh
   !> contains the initial state and every strike. steps_per_interval: one count, or one per expiry.
   type, public :: logsv_pde_pricer_t
      type(tensor_grid2d_t) :: grid
      logical :: has_grid = .false.
      integer, allocatable :: steps_per_interval(:)
      type(adi_config_t) :: adi = adi_config_t(theta=1.0_dp)
      logical :: quadratic_start = .true.
   contains
      procedure, private :: logsv_pde_price_chain, lsv_pde_price_chain
      procedure, private :: logsv_pde_price_chain_detailed, lsv_pde_price_chain_detailed
      generic :: price_chain => logsv_pde_price_chain, lsv_pde_price_chain
      generic :: price_chain_detailed => logsv_pde_price_chain_detailed, lsv_pde_price_chain_detailed
   end type logsv_pde_pricer_t

   !> positive local volatilities values(i_time, i_space): row i applies through times(i)
   !> (final row extends past it), interpolated linearly in space with constant extrapolation
   type, public :: local_vol_surface_t
      real(dp), allocatable :: times(:), values(:, :)
      type(grid1d_t) :: grid
      integer :: coordinate = COORD_LOG_FORWARD
   contains
      procedure :: evaluate => lv_evaluate
   end type local_vol_surface_t

   type, extends(coefficient_provider_1d_t), public :: local_vol_provider_1d_t
      type(local_vol_surface_t) :: surface
   contains
      procedure :: evaluate => lv_provider_evaluate
   end type local_vol_provider_1d_t

   type, public :: local_vol_pde_result_t
      type(vec_t), allocatable :: prices(:), implied_vols(:)
      type(pde_expiry_t), allocatable :: expiries(:)
      type(boundary_mass_1d_t), allocatable :: boundary_mass(:)
      real(dp) :: peak_negative_mass = 0.0_dp
      type(pde_diagnostics_t), allocatable :: steps(:)
   end type local_vol_pde_result_t

   !> LocalVolPdePricer. theta < 0 (default): two implicit Euler half steps replace the first
   !> step of each interval, then Crank-Nicolson; otherwise the given theta throughout.
   type, public :: local_vol_pde_pricer_t
      type(grid1d_t) :: grid
      logical :: has_grid = .false.
      integer :: steps_per_interval = 128
      real(dp) :: theta = -1.0_dp
   contains
      procedure :: price_chain => lv_pde_price_chain
      procedure :: price_chain_detailed => lv_pde_price_chain_detailed
   end type local_vol_pde_pricer_t

   public :: logsv_pde_default_grid, interval_time_grid, new_local_vol_surface, local_vol_default_grid, np_interp
   public :: new_parametric_local_vol, local_vol_surface_from_parametric_slices

contains

   ! ---------------------------------------------------------------- shared

   !> numpy.rint: round half to even
   pure real(dp) function rint(x)
      real(dp), intent(in) :: x
      rint = anint(x)
      if (abs(x - aint(x)) == 0.5_dp) rint = 2.0_dp*anint(0.5_dp*x)
   end function rint

   !> numpy.interp of one point
   pure real(dp) function np_interp(x, xp, fp) result(y)
      real(dp), intent(in) :: x, xp(:), fp(:)
      integer :: n, j
      real(dp) :: slope
      n = size(xp)
      if (x <= xp(1)) then
         y = fp(1)
      else if (x >= xp(n)) then
         y = fp(n)
      else
         j = searchsorted_left(xp, x)
         if (xp(j) == x) then
            y = fp(j)
         else
            j = j - 1
            slope = (fp(j + 1) - fp(j))/(xp(j + 1) - xp(j))
            y = slope*(x - xp(j)) + fp(j)
         end if
      end if
   end function np_interp

   !> discounted call/put values of a law with quadrature weights on the underlying nodes
   subroutine project_payoffs(weights, underlying, forward, discount, strikes, types, prices)
      real(dp), intent(in) :: weights(:), underlying(:), forward, discount, strikes(:)
      character(len=*), intent(in) :: types(:)
      real(dp), allocatable, intent(out) :: prices(:)
      integer :: k
      allocate (prices(size(strikes)))
      do k = 1, size(strikes)
         if (types(k) == 'C') then
            prices(k) = discount*dot_product(weights, max(underlying - strikes(k), 0.0_dp))
         else
            prices(k) = discount*dot_product(weights, max(strikes(k) - underlying, 0.0_dp))
         end if
      end do
   end subroutine project_payoffs

   subroutine check_vanillas(chain)
      type(option_chain_t), intent(in) :: chain
      integer :: i
      do i = 1, size(chain%ttms)
         if (any(chain%optiontypes_ttms(i)%v /= 'C' .and. chain%optiontypes_ttms(i)%v /= 'P')) &
            error stop 'the PDE pricers support only ordinary C and P contracts'
      end do
   end subroutine check_vanillas

   ! ---------------------------------------------------------------- LogSV

   subroutine logsv_coefficients_evaluate(self, time, grid, coefficients)
      class(logsv_pde_coefficients_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(tensor_grid2d_t), intent(in) :: grid
      type(pde2d_coefficients_t), intent(out) :: coefficients
      real(dp), allocatable :: sigma(:, :), variance(:, :), half(:, :)
      real(dp) :: eta
      if (.not. is_finite(time) .or. time < 0.0_dp) error stop 'time must be finite and nonnegative'
      eta = 1.0_dp
      if (self%use_backbone) eta = self%params%get_vol_backbone_eta(time)
      if (.not. is_finite(eta) .or. eta <= 0.0_dp) error stop 'the return volatility loading must be finite and positive'
      if (self%is_spot_measure .and. self%params%kappa2 < eta*self%params%beta) &
         error stop 'Q_MMA requires kappa2 >= eta * beta on every interval'
      if (grid%y%nodes(1) < 0.0_dp) error stop 'volatility nodes must be nonnegative'
      sigma = grid%y_mesh()
      variance = sigma**2
      half = 0.5_dp*eta**2*variance
      coefficients%variance_x = half
      if (self%is_spot_measure) then
         coefficients%drift_x = -half
      else
         coefficients%drift_x = half
      end if
      coefficients%covariance_xy = eta*self%params%beta*variance
      coefficients%drift_y = (self%params%kappa1 + self%params%kappa2*sigma)*(self%params%theta - sigma)
      if (.not. self%is_spot_measure) coefficients%drift_y = coefficients%drift_y + coefficients%covariance_xy
      coefficients%variance_y = 0.5_dp*self%params%vartheta2()*variance
      allocate (coefficients%discount(grid%nx(), grid%ny()))
      coefficients%discount = 0.0_dp
      call finalize_coefficients_2d(coefficients)
   end subroutine logsv_coefficients_evaluate

   !> mesh containing (0, sigma0) and every quoted strike (_default_grid); an active fixed
   !> log-forward jump widens the x domain by the drift and the count tail displacement
   function logsv_pde_default_grid(params, chain, return_loading, first_return_loading, jump) result(grid)
      type(logsv_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      real(dp), intent(in), optional :: return_loading, first_return_loading
      type(fixed_log_forward_jump_t), intent(in), optional :: jump
      type(tensor_grid2d_t) :: grid
      type(grid1d_t) :: x
      real(dp) :: loading, first_loading, scale, first_stdev, last_stdev, wing, width, first_span, last_span
      real(dp) :: upper, sigma_scale, low_span, high_span, lower_x, upper_x, maturity, count_mean, count, drift
      real(dp) :: displacement, comp
      real(dp), allocatable :: coords(:), sigma(:)
      integer :: i, half_intervals, n_left, n
      loading = 1.0_dp
      if (present(return_loading)) loading = return_loading
      first_loading = loading
      if (present(first_return_loading)) first_loading = first_return_loading
      n = size(chain%ttms)
      scale = max(params%theta, params%sigma0)
      first_stdev = first_loading*scale*sqrt(chain%ttms(1))
      last_stdev = loading*scale*sqrt(chain%ttms(n))
      wing = 0.0_dp
      do i = 1, n
         wing = max(wing, maxval(abs(log(chain%strikes_ttms(i)%v) - log(chain%forwards(i)))))
      end do
      width = max(8.0_dp*last_stdev, 1.25_dp*wing)
      lower_x = -width
      upper_x = width
      if (present(jump)) then
         if (jump%intensity > 0.0_dp .and. jump%jump_size /= 0.0_dp) then
            maturity = chain%ttms(n)
            comp = jump_compensator(jump)
            ! cover count tails under both the probability and forward-moment weights
            count_mean = maturity*max(jump%intensity, jump%intensity - comp)
            count = max(1.0_dp, real(poisson_isf(1.0e-10_dp, count_mean), dp))
            drift = maturity*comp
            displacement = count*jump%jump_size
            lower_x = lower_x + min(0.0_dp, drift) + min(0.0_dp, displacement)
            upper_x = upper_x + max(0.0_dp, drift) + max(0.0_dp, displacement)
         end if
      end if
      first_span = asinh(-lower_x/first_stdev) + asinh(upper_x/first_stdev)
      last_span = asinh(-lower_x/last_stdev) + asinh(upper_x/last_stdev)
      half_intervals = ceiling(60.0_dp*(first_span/last_span))
      x = grid1d_concentrated(lower_x, upper_x, 2*half_intervals + 1, 0.0_dp, first_stdev)
      upper = 8.0_dp*scale
      sigma_scale = 0.25_dp*params%sigma0
      low_span = asinh(params%sigma0/sigma_scale)
      high_span = asinh((upper - params%sigma0)/sigma_scale)
      n_left = int(min(max(rint(80.0_dp*low_span/(low_span + high_span)), 1.0_dp), 79.0_dp))
      coords = [linspace(-low_span, 0.0_dp, n_left + 1), linspace(0.0_dp, high_span, 81 - n_left)]
      coords = [coords(1:n_left + 1), coords(n_left + 3:)]
      sigma = params%sigma0 + sigma_scale*sinh(coords)
      sigma(1) = 0.0_dp
      sigma(size(sigma)) = upper
      grid = new_tensor_grid2d(x, new_grid1d(sigma))
   end function logsv_pde_default_grid

   function logsv_pde_price_chain(self, chain, params) result(prices)
      class(logsv_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      type(vec_t), allocatable :: prices(:)
      type(logsv_pde_result_t) :: r
      r = self%price_chain_detailed(chain, params, invert=.false.)
      prices = r%prices
   end function logsv_pde_price_chain

   !> discounted raw prices, Black implied vols and numerical diagnostics
   function logsv_pde_price_chain_detailed(self, chain, params, invert) result(res)
      class(logsv_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(logsv_params_t), intent(in) :: params
      logical, intent(in), optional :: invert
      type(logsv_pde_result_t) :: res
      type(tensor_grid2d_t) :: grid
      type(logsv_pde_coefficients_t) :: provider
      type(pde2d_adi_solver_t) :: solver
      type(pde_solution_2d_t) :: law
      type(boundary_set_2d_t) :: bounds
      integer, allocatable :: counts(:)
      real(dp), allocatable :: times(:), seg(:)
      real(dp) :: start
      integer :: i, n
      call check_vanillas(chain)
      n = size(chain%ttms)
      counts = step_counts(self, n)
      if (params%has_backbone()) &
         error stop 'for vol backbone term structures pass new_lsv_model(params) to the LogSV PDE pricer'
      if (params%kappa2 < params%beta) error stop 'Q_MMA requires the true-martingale condition kappa2 >= beta'
      if (self%has_grid) then
         grid = self%grid
      else
         grid = logsv_pde_default_grid(params, chain)
      end if
      call check_initial_state(grid, params%sigma0)
      times = [0.0_dp]
      start = 0.0_dp
      do i = 1, n
         seg = interval_time_grid(start, chain%ttms(i), counts(i), self%quadratic_start)
         times = [times, seg(2:)]
         start = chain%ttms(i)
      end do
      provider%params = params
      provider%is_time_dependent = .false.
      bounds%x = pair_natural()
      bounds%y = pair_natural()
      solver%config = self%adi
      law = solver%solve(grid, provider, bounds, PDE_FORWARD, times, grid%project_delta(0.0_dp, params%sigma0), &
                         save_times=chain%ttms)
      call project_states(chain, grid, law%saved_values, law%saved_times, law%diagnostics, invert, res)
   end function logsv_pde_price_chain_detailed

   !> positive step counts per expiry interval from steps_per_interval (default 128)
   function step_counts(self, n) result(counts)
      class(logsv_pde_pricer_t), intent(in) :: self
      integer, intent(in) :: n
      integer, allocatable :: counts(:)
      if (allocated(self%steps_per_interval)) then
         if (size(self%steps_per_interval) == 1) then
            allocate (counts(n))
            counts = self%steps_per_interval(1)
         else
            if (size(self%steps_per_interval) /= n) error stop 'steps_per_interval must have one count per expiry'
            counts = self%steps_per_interval
         end if
      else
         allocate (counts(n))
         counts = 128
      end if
      if (any(counts < 1)) error stop 'steps_per_interval must contain positive integers'
   end function step_counts

   subroutine check_initial_state(grid, sigma0)
      type(tensor_grid2d_t), intent(in) :: grid
      real(dp), intent(in) :: sigma0
      if (.not. (grid%x%nodes(1) < 0.0_dp .and. 0.0_dp < grid%x%nodes(grid%nx()) .and. &
                 0.0_dp <= grid%y%nodes(1) .and. grid%y%nodes(1) < sigma0 .and. &
                 sigma0 < grid%y%nodes(grid%ny()))) &
         error stop 'initial (0, sigma0) must be interior, with nonnegative volatility'
   end subroutine check_initial_state

   !> project raw payoffs and diagnostics from the joint laws states(:, :, i) at the expiries
   subroutine project_states(chain, grid, states, state_times, steps, invert, res)
      type(option_chain_t), intent(in) :: chain
      type(tensor_grid2d_t), intent(in) :: grid
      real(dp), intent(in) :: states(:, :, :), state_times(:)
      type(pde_diagnostics_2d_t), intent(in) :: steps(:)
      logical, intent(in), optional :: invert
      type(logsv_pde_result_t), intent(out) :: res
      real(dp), allocatable :: weights(:), relative_spot(:), parity(:)
      real(dp) :: f, d, mass, moment
      integer :: i, n
      n = size(chain%ttms)
      relative_spot = exp(grid%x%nodes)
      allocate (res%prices(n), res%expiries(n), res%boundary_mass(n))
      do i = 1, n
         weights = grid%marginalize_y(states(:, :, i))*grid%x%weights
         f = chain%forwards(i)
         d = chain%discfactors(i)
         call project_payoffs(weights, f*relative_spot, f, d, chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                              res%prices(i)%v)
         mass = sum(weights)
         moment = dot_product(weights, relative_spot)
         parity = d*(f*(moment - 1.0_dp) - chain%strikes_ttms(i)%v*(mass - 1.0_dp))
         res%expiries(i) = pde_expiry_t(state_times(i), mass, moment, &
                                        -grid%integrate(min(states(:, :, i), 0.0_dp)), maxval(abs(parity)))
         res%boundary_mass(i) = grid%boundary_mass(states(:, :, i))
      end do
      res%steps = steps
      if (present(invert)) then
         if (.not. invert) return
      end if
      res%implied_vols = chain%compute_model_ivols_from_chain_data(res%prices)
   end subroutine project_states

   function lsv_pde_price_chain(self, chain, params) result(prices)
      class(logsv_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(lsv_model_t), intent(in) :: params
      type(vec_t), allocatable :: prices(:)
      type(logsv_pde_result_t) :: r
      r = self%price_chain_detailed(chain, params, invert=.false.)
      prices = r%prices
   end function lsv_pde_price_chain

   !> LSV path: leverage surface, backbone and fixed log-forward jump; each leverage or
   !> backbone knot splits the integration and receives the interval's step count
   function lsv_pde_price_chain_detailed(self, chain, params, invert) result(res)
      class(logsv_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(lsv_model_t), intent(in) :: params
      logical, intent(in), optional :: invert
      type(logsv_pde_result_t) :: res
      type(tensor_grid2d_t) :: grid
      type(pde2d_adi_solver_t) :: solver
      type(pde_diagnostics_2d_t), allocatable :: steps(:)
      integer, allocatable :: counts(:)
      real(dp), allocatable :: knots(:), ends(:), loadings(:), states(:, :, :), values(:, :)
      real(dp) :: first, last, time, first_loading
      integer :: i, n
      call check_vanillas(chain)
      n = size(chain%ttms)
      counts = step_counts(self, n)
      if (self%has_grid) then
         grid = self%grid
      else
         first = chain%ttms(1)
         last = chain%ttms(n)
         knots = params%time_knots()
         ends = union_sorted(pack(knots, knots > 0.0_dp .and. knots < last), [first, last])
         allocate (loadings(size(ends)))
         do i = 1, size(ends)
            loadings(i) = params%max_return_loading(ends(i))
         end do
         first_loading = maxval(loadings, mask=ends <= first)
         if (params%has_jump) then
            grid = logsv_pde_default_grid(params%params, chain, maxval(loadings), first_loading, params%jump)
         else
            grid = logsv_pde_default_grid(params%params, chain, maxval(loadings), first_loading)
         end if
      end if
      call check_initial_state(grid, params%params%sigma0)
      solver%config = self%adi
      values = grid%project_delta(0.0_dp, params%params%sigma0)
      time = 0.0_dp
      allocate (states(grid%nx(), grid%ny(), n), steps(0))
      do i = 1, n
         call lsv_advance(params, grid, solver, time, values, chain%ttms(i), counts(i), self%quadratic_start, steps)
         states(:, :, i) = values
      end do
      do i = 1, size(steps)
         steps(i)%step_index = i - 1
      end do
      call project_states(chain, grid, states, chain%ttms, steps, invert, res)
   end function lsv_pde_price_chain_detailed

   real(dp) function logsv_peak_negative(self)
      class(logsv_pde_result_t), intent(in) :: self
      logsv_peak_negative = maxval(self%steps%negative_mass)
   end function logsv_peak_negative

   ! ---------------------------------------------------------------- local volatility

   function new_local_vol_surface(times, grid, values, coordinate) result(s)
      real(dp), intent(in) :: times(:), values(:, :)
      type(grid1d_t), intent(in) :: grid
      integer, intent(in), optional :: coordinate
      type(local_vol_surface_t) :: s
      integer :: n
      n = size(times)
      if (n == 0 .or. any(times < 0.0_dp)) error stop 'times must be non-negative and strictly increasing'
      if (n > 1) then
         if (any(times(2:) - times(:n - 1) <= 0.0_dp)) error stop 'times must be non-negative and strictly increasing'
      end if
      if (size(values, 1) /= n .or. size(values, 2) /= grid%size()) &
         error stop 'local-volatility values must have shape (n_times, n_space)'
      if (any(values <= 0.0_dp)) error stop 'local-volatility values must be strictly positive'
      s%times = times
      s%values = values
      s%grid = grid
      if (present(coordinate)) s%coordinate = coordinate
      if (s%coordinate == COORD_LEVEL .and. grid%nodes(1) < 0.0_dp) &
         error stop 'a level surface requires non-negative asset nodes'
   end function new_local_vol_surface

   !> first bucket ending at or after time, interpolated in space
   function lv_evaluate(self, time, points) result(v)
      class(local_vol_surface_t), intent(in) :: self
      real(dp), intent(in) :: time, points(:)
      real(dp) :: v(size(points))
      integer :: k, j
      if (.not. is_finite(time) .or. time < 0.0_dp) error stop 'evaluation time must be finite and non-negative'
      k = min(searchsorted_left(self%times, time), size(self%times))
      do j = 1, size(points)
         v(j) = np_interp(points(j), self%grid%nodes, self%values(k, :))
      end do
   end function lv_evaluate

   subroutine lv_provider_evaluate(self, time, grid, coefficients)
      class(local_vol_provider_1d_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(grid1d_t), intent(in) :: grid
      type(pde1d_coefficients_t), intent(out) :: coefficients
      real(dp), allocatable :: vol(:)
      vol = self%surface%evaluate(time, grid%nodes)
      if (self%surface%coordinate == COORD_LOG_FORWARD) then
         coefficients%variance = 0.5_dp*vol*vol
         coefficients%drift = -coefficients%variance
      else
         if (grid%nodes(1) < 0.0_dp) error stop 'level local-volatility PDE requires non-negative grid nodes'
         coefficients%variance = 0.5_dp*(vol*grid%nodes)**2
         allocate (coefficients%drift(grid%size()))
         coefficients%drift = 0.0_dp
      end if
      allocate (coefficients%discount(grid%size()))
      coefficients%discount = 0.0_dp
   end subroutine lv_provider_evaluate

   !> ParametricLocalVolFormula with validated family, parameter count and weight in (0, 1)
   function new_parametric_local_vol(family, parameters, weight) result(f)
      integer, intent(in) :: family
      real(dp), intent(in) :: parameters(:)
      real(dp), intent(in), optional :: weight
      type(parametric_local_vol_t) :: f
      integer, parameter :: counts(5) = [1, 2, 2, 3, 5]
      if (family < LV_FLAT .or. family > LV_WING) error stop 'family must be a local-volatility family'
      if (size(parameters) /= counts(family)) error stop 'parameter count does not match the local-volatility family'
      if (.not. all(is_finite(parameters))) error stop 'local-volatility parameters must be finite'
      f%family = family
      f%parameters = parameters
      if (present(weight)) f%weight = weight
      if (.not. is_finite(f%weight) .or. .not. (0.0_dp < f%weight .and. f%weight < 1.0_dp)) &
         error stop 'weight must be finite and in (0, 1)'
   end function new_parametric_local_vol

   pure function skew_factor(x, skew, weight) result(v)
      real(dp), intent(in) :: x(:), skew, weight
      real(dp) :: v(size(x))
      v = 0.5_dp*((1.0_dp + weight) + (1.0_dp - weight)*tanh(((1.0_dp + weight)/(1.0_dp - weight))*(skew - 1.0_dp)*x))
   end function skew_factor

   pure function smile_factor(x, smile) result(v)
      real(dp), intent(in) :: x(:), smile
      real(dp) :: v(size(x))
      v = sqrt(1.0_dp + (smile*x)**2)
   end function smile_factor

   !> the formula before validating positivity
   function plv_raw_evaluate(self, log_moneyness) result(v)
      class(parametric_local_vol_t), intent(in) :: self
      real(dp), intent(in) :: log_moneyness(:)
      real(dp) :: v(size(log_moneyness))
      if (.not. all(is_finite(log_moneyness))) error stop 'log_moneyness must be finite'
      associate (p => self%parameters, x => log_moneyness)
         select case (self%family)
         case (LV_FLAT)
            v = p(1)
         case (LV_SKEW)
            v = p(1)*skew_factor(x, p(2), self%weight)
         case (LV_SMILE)
            v = p(1)*smile_factor(x, p(2))
         case (LV_PRODUCT)
            v = p(1)*skew_factor(x, p(2), self%weight)*smile_factor(x, p(3))
         case default
            v = p(1) + p(2)*x + p(3)*x*x + merge(p(4), p(5), x < 0.0_dp)*x**4
         end select
      end associate
   end function plv_raw_evaluate

   !> local volatility, rejecting non-positive values
   function plv_evaluate(self, log_moneyness) result(v)
      class(parametric_local_vol_t), intent(in) :: self
      real(dp), intent(in) :: log_moneyness(:)
      real(dp) :: v(size(log_moneyness))
      v = self%raw_evaluate(log_moneyness)
      if (.not. all(is_finite(v)) .or. any(v <= 0.0_dp)) &
         error stop 'parametric local volatility must remain finite and strictly positive'
   end function plv_evaluate

   !> PDE half-variance coefficient 0.5 sigma^2
   function plv_half_variance(self, log_moneyness) result(v)
      class(parametric_local_vol_t), intent(in) :: self
      real(dp), intent(in) :: log_moneyness(:)
      real(dp) :: v(size(log_moneyness))
      v = self%evaluate(log_moneyness)
      v = 0.5_dp*v*v
   end function plv_half_variance

   !> LocalVolSurface.from_parametric_slices: one formula per maturity on a log-forward grid
   function local_vol_surface_from_parametric_slices(times, grid, slices) result(s)
      real(dp), intent(in) :: times(:)
      type(grid1d_t), intent(in) :: grid
      type(parametric_local_vol_t), intent(in) :: slices(:)
      type(local_vol_surface_t) :: s
      real(dp), allocatable :: values(:, :)
      integer :: i
      if (size(times) == 0) error stop 'times must be a nonempty vector'
      if (size(slices) /= size(times)) error stop 'one parametric slice is required per time'
      allocate (values(size(times), grid%size()))
      do i = 1, size(times)
         values(i, :) = slices(i)%evaluate(grid%nodes)
      end do
      s = new_local_vol_surface(times, grid, values, COORD_LOG_FORWARD)
   end function local_vol_surface_from_parametric_slices

   !> log-spaced domain around the unit forward (or the initial level) wide enough for the
   !> largest bucket volatilities and the quoted strikes
   function local_vol_default_grid(chain, surface) result(grid)
      type(option_chain_t), intent(in) :: chain
      type(local_vol_surface_t), intent(in) :: surface
      type(grid1d_t) :: grid
      real(dp), allocatable :: ends(:), dt(:)
      real(dp) :: last, sd, levels
      integer :: i, row
      last = chain%ttms(size(chain%ttms))
      levels = 0.0_dp
      do i = 1, size(chain%ttms)
         levels = max(levels, maxval(abs(log(chain%strikes_ttms(i)%v) - log(chain%forwards(i)))))
      end do
      ends = [pack(surface%times, surface%times > 0.0_dp .and. surface%times < last), last]
      dt = ends - [0.0_dp, ends(:size(ends) - 1)]
      sd = 0.0_dp
      do i = 1, size(ends)
         row = min(searchsorted_left(surface%times, ends(i)), size(surface%times))
         sd = sd + dt(i)*maxval(surface%values(row, :))**2
      end do
      sd = sqrt(sd)
      grid = grid1d_concentrated(-max(8.0_dp*sd, 1.25_dp*levels, 1e-4_dp), max(8.0_dp*sd, 1.25_dp*levels, 1e-4_dp), &
                                 401, 0.0_dp, max(sd, 1e-5_dp))
      if (surface%coordinate == COORD_LEVEL) grid = new_grid1d(chain%forwards(1)*exp(grid%nodes))
   end function local_vol_default_grid

   function lv_pde_price_chain(self, chain, surface, time_grid) result(prices)
      class(local_vol_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(local_vol_surface_t), intent(in) :: surface
      real(dp), intent(in), optional :: time_grid(:)
      type(vec_t), allocatable :: prices(:)
      type(local_vol_pde_result_t) :: r
      r = self%price_chain_detailed(chain, surface, time_grid, invert=.false.)
      prices = r%prices
   end function lv_pde_price_chain

   !> propagate the unit point mass once through all buckets and project raw payoffs
   function lv_pde_price_chain_detailed(self, chain, surface, time_grid, invert) result(res)
      class(local_vol_pde_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(local_vol_surface_t), intent(in) :: surface
      real(dp), intent(in), optional :: time_grid(:)
      logical, intent(in), optional :: invert
      type(local_vol_pde_result_t) :: res
      type(grid1d_t) :: grid
      type(local_vol_provider_1d_t) :: provider
      type(static_provider_1d_t) :: fixed
      type(pde1d_solver_t) :: solver, startup
      type(pde_solution_1d_t) :: law
      type(boundary_pair_t) :: bounds
      real(dp), allocatable :: knots(:), ends(:), times(:), state(:), nodes(:), underlying(:), w(:), parity(:)
      type(pde_diagnostics_t), allocatable :: steps(:)
      real(dp) :: start_value, start, end, mid, last, f, d, mass, moment
      logical :: relative, use_startup
      integer :: i, k, n, seg, n_seg
      call check_vanillas(chain)
      if (self%steps_per_interval < 1) error stop 'steps_per_interval must be a positive integer'
      n = size(chain%ttms)
      last = chain%ttms(n)
      relative = surface%coordinate == COORD_LOG_FORWARD
      start_value = 0.0_dp
      if (.not. relative) then
         start_value = chain%forwards(1)
         if (any(chain%forwards /= start_value)) &
            error stop 'absolute level dynamics require a constant forward across expiries'
      end if
      if (self%has_grid) then
         grid = self%grid
      else
         grid = local_vol_default_grid(chain, surface)
      end if
      if (.not. (grid%nodes(1) < start_value .and. start_value < grid%nodes(grid%size()))) &
         error stop 'the initial state must be inside the solver grid'
      if (present(time_grid)) then
         if (size(time_grid) < 2) error stop 'time_grid must increase from zero to the last maturity'
         if (time_grid(1) /= 0.0_dp .or. time_grid(size(time_grid)) /= last .or. &
             any(time_grid(2:) - time_grid(:size(time_grid) - 1) <= 0.0_dp)) &
            error stop 'time_grid must increase from zero to the last maturity'
      end if
      knots = pack(surface%times, surface%times > 0.0_dp .and. surface%times < last)
      ends = union_sorted(chain%ttms, knots)
      provider%surface = surface
      use_startup = self%theta < 0.0_dp
      solver%config%theta = merge(0.5_dp, self%theta, use_startup)
      startup%config%theta = 1.0_dp
      bounds = pair_natural()
      state = grid%project_delta(start_value)
      if (relative) then
         nodes = exp(grid%nodes)
      else
         nodes = grid%nodes
      end if
      allocate (res%prices(n), res%expiries(n), res%boundary_mass(n), steps(0))
      res%peak_negative_mass = 0.0_dp
      start = 0.0_dp
      i = 1
      do k = 1, size(ends)
         end = ends(k)
         call provider%evaluate(end, grid, fixed%coefficients)
         fixed%is_time_dependent = .false.
         if (present(time_grid)) then
            times = [start, pack(time_grid, time_grid > start .and. time_grid < end), end]
         else
            times = unique_sorted(linspace(start, end, self%steps_per_interval + 1))
         end if
         n_seg = merge(2, 1, use_startup)
         do seg = 1, n_seg
            if (use_startup .and. seg == 1) then
               mid = start + 0.5_dp*(times(2) - start)
               law = startup%solve(grid, fixed, bounds, PDE_FORWARD, unique_sorted([start, mid, times(2)]), state)
               times = times(2:)
            else
               if (size(times) < 2) cycle
               law = solver%solve(grid, fixed, bounds, PDE_FORWARD, times, state)
            end if
            state = law%values
            res%peak_negative_mass = max(res%peak_negative_mass, maxval(law%diagnostics%negative_mass))
            law%diagnostics%step_index = law%diagnostics%step_index + size(steps)
            steps = [steps, law%diagnostics]
         end do
         if (i <= n) then
            if (end == chain%ttms(i)) then
               f = chain%forwards(i)
               d = chain%discfactors(i)
               if (relative) then
                  underlying = f*nodes
               else
                  underlying = nodes
               end if
               w = grid%weights*state
               call project_payoffs(w, underlying, f, d, chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                    res%prices(i)%v)
               mass = sum(w)
               moment = dot_product(w, underlying)
               parity = d*((moment - f) - chain%strikes_ttms(i)%v*(mass - 1.0_dp))
               res%expiries(i) = pde_expiry_t(end, mass, moment/f, law%diagnostics(size(law%diagnostics))%negative_mass, &
                                              maxval(abs(parity)))
               res%boundary_mass(i) = grid%boundary_mass(state)
               i = i + 1
            end if
         end if
         start = end
      end do
      res%steps = steps
      if (present(invert)) then
         if (.not. invert) return
      end if
      res%implied_vols = chain%compute_model_ivols_from_chain_data(res%prices)
   end function lv_pde_price_chain_detailed

end module svm_pde_pricers
