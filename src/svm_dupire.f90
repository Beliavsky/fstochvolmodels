!> Dupire local variance from discounted European calls on an absolute-strike grid, its
!> conversion to piecewise-constant variance buckets for PDE pricing, and the sparse
!> local-volatility smile fit to five six-month quotes.
!>
!> Translates fitters/dupire.py (CallSurface, DupireRepairPolicy, DupireRecoverer,
!> DupireResult.to_local_vol_surface with its sequential bucket fit), fitters/sparse_local_vol.py
!> and the call-slice no-arbitrage check of fitters/surface_checks.py (check_call_slice).
!> Derivatives use local polynomial stencils of up to five points; carry and discounting use
!> numpy.gradient with second-order edges.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_dupire
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, interp1, ncdf_exact, linspace
   use svm_bsm, only: bsm_slice_prices, bsm_slice_vegas
   use svm_option_chain, only: option_chain_t, new_option_chain, slice_to_chain
   use svm_pde_grids, only: grid1d_t, new_grid1d, grid1d_uniform, grid1d_concentrated
   use svm_pde_1d, only: PDE_FORWARD, pde1d_coefficients_t, operator1d_t, build_operator1d, pair_natural
   use svm_pde_tridiagonal, only: tridiag_t
   use svm_pde_jumps, only: forward_translation_t, build_forward_translation, poisson_isf, expm1_exact
   use svm_pde_pricers, only: local_vol_surface_t, new_local_vol_surface, local_vol_pde_pricer_t, &
                              local_vol_pde_result_t, pde_expiry_t
   use svm_lsv, only: fixed_log_forward_jump_t, jump_compensator
   use svm_least_squares, only: residual_function_t, least_squares, least_squares_result_t, condition_number
   implicit none
   private

   !> CallSurface: discounted calls(time, strike) with forwards and discount factors per time
   type, public :: call_surface_t
      real(dp), allocatable :: times(:), strikes(:), calls(:, :), forwards(:), discount_factors(:)
   end type call_surface_t

   !> DupireRepairPolicy: floor/cap replacement applied after raw recovery
   type, public :: dupire_repair_policy_t
      real(dp) :: variance_floor = 1.0e-6_dp, variance_cap = 9.0_dp
   end type dupire_repair_policy_t

   !> DupireResult
   type, public :: dupire_result_t
      type(call_surface_t) :: call_surface
      real(dp), allocatable :: call_time_derivative(:, :), call_strike_derivative(:, :)
      real(dp), allocatable :: call_strike_second_derivative(:, :), numerator(:, :), denominator(:, :)
      real(dp), allocatable :: raw_local_variance(:, :), local_variance(:, :), local_volatility(:, :)
      logical, allocatable :: valid_mask(:, :), interior_mask(:, :), repaired_mask(:, :)
      logical :: has_jump = .false.
      type(fixed_log_forward_jump_t) :: jump
      real(dp), allocatable :: jump_values(:, :)
      logical, allocatable :: jump_extrapolated_mask(:, :)
      logical :: has_repair_policy = .false.
      type(dupire_repair_policy_t) :: repair_policy
   contains
      procedure :: to_local_vol_surface => dr_to_local_vol_surface
   end type dupire_result_t

   !> DupireRecoverer
   type, public :: dupire_recoverer_t
      real(dp) :: numerator_tolerance = 0.0_dp, denominator_tolerance = 1.0e-12_dp
   contains
      procedure :: continuous => rec_continuous
      procedure :: jump_adjusted => rec_jump_adjusted
   end type dupire_recoverer_t

   !> one named no-arbitrage check: status 'pass', 'fail' or 'not_checked'
   type, public :: surface_check_t
      character(len=24) :: check_id = ''
      character(len=12) :: status = ''
      real(dp) :: value = 0.0_dp
      integer :: location = 0
   end type surface_check_t

   !> SparseLocalVolFit
   type, public :: sparse_local_vol_fit_t
      type(local_vol_surface_t) :: surface
      real(dp), allocatable :: time_grid(:), residual_iv_bp(:), refined_iv_bp(:)
      real(dp) :: condition_number = 0.0_dp
      integer, allocatable :: active_bounds(:)
      type(pde_expiry_t) :: density_diagnostics
      character(len=20) :: status = ''
      integer :: grid_size = 0
      real(dp) :: log_width = 0.0_dp, spot = 0.0_dp, native_forward = 0.0_dp, native_discount = 0.0_dp
   end type sparse_local_vol_fit_t

   type, extends(residual_function_t) :: sparse_residual_t
      type(option_chain_t) :: chain
      type(local_vol_pde_pricer_t) :: pricer
      type(grid1d_t) :: space
      real(dp), allocatable :: mesh(:), targets(:), vegas(:)
      real(dp) :: t = 0.0_dp
   contains
      procedure :: residual => sparse_residual
   end type sparse_residual_t

   public :: new_call_surface, dupire_differentiate, np_gradient, check_call_slice, fit_sparse_local_vol

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   !> validated call surface; forwards and discount factors per time
   function new_call_surface(times, strikes, calls, forwards, discount_factors) result(s)
      real(dp), intent(in) :: times(:), strikes(:), calls(:, :)
      real(dp), intent(in), optional :: forwards(:), discount_factors(:)
      type(call_surface_t) :: s
      integer :: n
      n = size(times)
      if (n < 3 .or. any(times <= 0.0_dp) .or. any(times(2:) - times(:n - 1) <= 0.0_dp)) &
         error stop 'times must contain at least three positive increasing values'
      if (size(strikes) < 3 .or. any(strikes <= 0.0_dp) .or. any(strikes(2:) - strikes(:size(strikes) - 1) <= 0.0_dp)) &
         error stop 'strikes must contain at least three positive increasing values'
      if (size(calls, 1) /= n .or. size(calls, 2) /= size(strikes)) error stop 'calls must have shape (n_times, n_strikes)'
      s%times = times
      s%strikes = strikes
      s%calls = calls
      if (present(forwards)) then
         if (size(forwards) == 1) then
            s%forwards = [(forwards(1), n = 1, size(times))]
         else
            s%forwards = forwards
         end if
      else
         s%forwards = [(1.0_dp, n = 1, size(times))]
      end if
      if (present(discount_factors)) then
         if (size(discount_factors) == 1) then
            s%discount_factors = [(discount_factors(1), n = 1, size(times))]
         else
            s%discount_factors = discount_factors
         end if
      else
         s%discount_factors = [(1.0_dp, n = 1, size(times))]
      end if
      if (size(s%forwards) /= size(times) .or. any(s%forwards <= 0.0_dp)) error stop 'forwards must be positive per time'
      if (size(s%discount_factors) /= size(times) .or. any(s%discount_factors <= 0.0_dp)) &
         error stop 'discount_factors must be positive per time'
   end function new_call_surface

   !> numpy.gradient(y, x, edge_order=2) on a nonuniform axis
   function np_gradient(y, x) result(g)
      real(dp), intent(in) :: y(:), x(:)
      real(dp) :: g(size(y))
      real(dp) :: h1, h2
      integer :: n, i
      n = size(y)
      do i = 2, n - 1
         h1 = x(i) - x(i - 1)
         h2 = x(i + 1) - x(i)
         g(i) = (-h2/(h1*(h1 + h2)))*y(i - 1) + ((h2 - h1)/(h1*h2))*y(i) + (h1/(h2*(h1 + h2)))*y(i + 1)
      end do
      h1 = x(2) - x(1)
      h2 = x(3) - x(2)
      g(1) = -((2.0_dp*h1 + h2)/(h1*(h1 + h2)))*y(1) + ((h1 + h2)/(h1*h2))*y(2) - (h1/(h2*(h1 + h2)))*y(3)
      h1 = x(n - 1) - x(n - 2)
      h2 = x(n) - x(n - 1)
      g(n) = (h2/(h1*(h1 + h2)))*y(n - 2) - ((h1 + h2)/(h1*h2))*y(n - 1) + ((2.0_dp*h2 + h1)/(h2*(h1 + h2)))*y(n)
   end function np_gradient

   !> derivative of order 1 or 2 along an axis (1 = rows, 2 = columns) of values with local
   !> polynomial weights on up to five adjacent coordinates (_differentiate)
   function dupire_differentiate(values, coordinates, axis, order) result(r)
      real(dp), intent(in) :: values(:, :), coordinates(:)
      integer, intent(in) :: axis, order
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp), allocatable :: system(:, :), target(:), w(:), offsets(:)
      real(dp) :: scale
      integer :: n, m, half, start, i, p, j
      n = size(coordinates)
      m = min(5, n)
      if (m <= order) error stop 'coordinate axis is too short for the derivative order'
      half = m/2
      allocate (system(m, m), target(m))
      do i = 1, n
         start = min(max(i - half, 1), n - m + 1)
         offsets = coordinates(start:start + m - 1) - coordinates(i)
         scale = maxval(abs(offsets))
         do p = 1, m
            system(p, :) = (offsets/scale)**(p - 1)
         end do
         target = 0.0_dp
         target(order + 1) = merge(1.0_dp, 2.0_dp, order == 1)
         w = solve_dense(system, target)/scale**order
         if (axis == 1) then
            r(i, :) = 0.0_dp
            do j = 1, m
               r(i, :) = r(i, :) + w(j)*values(start + j - 1, :)
            end do
         else
            r(:, i) = 0.0_dp
            do j = 1, m
               r(:, i) = r(:, i) + w(j)*values(:, start + j - 1)
            end do
         end if
      end do
   end function dupire_differentiate

   !> Gaussian elimination with partial pivoting for a small dense system
   function solve_dense(a0, b0) result(x)
      real(dp), intent(in) :: a0(:, :), b0(:)
      real(dp) :: x(size(b0)), a(size(b0), size(b0)), b(size(b0)), row(size(b0)), t
      integer :: n, k, p, i
      n = size(b0)
      a = a0
      b = b0
      do k = 1, n
         p = k - 1 + maxloc(abs(a(k:n, k)), 1)
         if (p /= k) then
            row = a(k, :); a(k, :) = a(p, :); a(p, :) = row
            t = b(k); b(k) = b(p); b(p) = t
         end if
         do i = k + 1, n
            t = a(i, k)/a(k, k)
            a(i, k:n) = a(i, k:n) - t*a(k, k:n)
            b(i) = b(i) - t*b(k)
         end do
      end do
      do i = n, 1, -1
         x(i) = (b(i) - sum(a(i, i + 1:n)*x(i + 1:n)))/a(i, i)
      end do
   end function solve_dense

   !> recover annualized local variance with deterministic carry and discounting
   function rec_continuous(self, surface, repair_policy) result(res)
      class(dupire_recoverer_t), intent(in) :: self
      type(call_surface_t), intent(in) :: surface
      type(dupire_repair_policy_t), intent(in), optional :: repair_policy
      type(dupire_result_t) :: res
      res = recover(self, surface, repair_policy)
   end function rec_continuous

   !> recover diffusion variance after removing the compensated fixed-log-jump term
   function rec_jump_adjusted(self, surface, jump, repair_policy) result(res)
      class(dupire_recoverer_t), intent(in) :: self
      type(call_surface_t), intent(in) :: surface
      type(fixed_log_forward_jump_t), intent(in) :: jump
      type(dupire_repair_policy_t), intent(in), optional :: repair_policy
      type(dupire_result_t) :: res
      res = recover(self, surface, repair_policy, jump)
   end function rec_jump_adjusted

   function recover(self, surface, repair_policy, jump) result(res)
      class(dupire_recoverer_t), intent(in) :: self
      type(call_surface_t), intent(in) :: surface
      type(dupire_repair_policy_t), intent(in), optional :: repair_policy
      type(fixed_log_forward_jump_t), intent(in), optional :: jump
      type(dupire_result_t) :: res
      real(dp), allocatable :: short_rate(:), growth(:), dividend(:)
      integer :: nt, nk, i
      nt = size(surface%times)
      nk = size(surface%strikes)
      res%call_surface = surface
      res%call_time_derivative = dupire_differentiate(surface%calls, surface%times, 1, 1)
      res%call_strike_derivative = dupire_differentiate(surface%calls, surface%strikes, 2, 1)
      res%call_strike_second_derivative = dupire_differentiate(surface%calls, surface%strikes, 2, 2)
      short_rate = -np_gradient(log(surface%discount_factors), surface%times)
      growth = np_gradient(log(surface%forwards), surface%times)
      dividend = short_rate - growth
      allocate (res%numerator(nt, nk), res%denominator(nt, nk))
      do i = 1, nt
         res%numerator(i, :) = res%call_time_derivative(i, :) + dividend(i)*surface%calls(i, :) + &
                               growth(i)*surface%strikes*res%call_strike_derivative(i, :)
         res%denominator(i, :) = 0.5_dp*surface%strikes**2*res%call_strike_second_derivative(i, :)
      end do
      if (present(jump)) then
         res%has_jump = .true.
         res%jump = jump
         call jump_adjustment(surface, res%call_strike_derivative, jump, res%jump_values, res%jump_extrapolated_mask)
         res%numerator = res%numerator - res%jump_values
      end if
      res%raw_local_variance = res%numerator/res%denominator
      res%valid_mask = is_finite(res%raw_local_variance) .and. is_finite(res%numerator) .and. &
                       is_finite(res%denominator) .and. res%numerator > self%numerator_tolerance .and. &
                       res%denominator > self%denominator_tolerance
      allocate (res%interior_mask(nt, nk))
      res%interior_mask = .true.
      res%interior_mask([1, nt], :) = .false.
      res%interior_mask(:, [1, nk]) = .false.
      if (present(repair_policy)) then
         res%has_repair_policy = .true.
         res%repair_policy = repair_policy
         res%local_variance = merge(res%raw_local_variance, repair_policy%variance_floor, res%valid_mask)
         res%local_variance = min(max(res%local_variance, repair_policy%variance_floor), repair_policy%variance_cap)
         res%repaired_mask = (.not. res%valid_mask) .or. (res%local_variance /= res%raw_local_variance)
      else
         res%local_variance = res%raw_local_variance
         allocate (res%repaired_mask(nt, nk))
         res%repaired_mask = .false.
      end if
      allocate (res%local_volatility(nt, nk))
      where (is_finite(res%local_variance) .and. res%local_variance >= 0.0_dp)
         res%local_volatility = sqrt(res%local_variance)
      elsewhere
         res%local_volatility = nan()
      end where
   end function recover

   !> discounted call generator of a compensated Poisson translation (_jump_adjustment)
   subroutine jump_adjustment(surface, call_strike, jump, values, outside)
      type(call_surface_t), intent(in) :: surface
      real(dp), intent(in) :: call_strike(:, :)
      type(fixed_log_forward_jump_t), intent(in) :: jump
      real(dp), allocatable, intent(out) :: values(:, :)
      logical, allocatable, intent(out) :: outside(:, :)
      real(dp), allocatable :: shifted(:), slopes(:, :), scaled_change(:, :)
      integer, allocatable :: left(:)
      real(dp) :: factor
      integer :: nk, nt, k
      nt = size(surface%times)
      nk = size(surface%strikes)
      allocate (values(nt, nk), outside(nt, nk))
      if (jump%intensity == 0.0_dp .or. jump%jump_size == 0.0_dp) then
         values = 0.0_dp
         outside = .false.
         return
      end if
      factor = exp(jump%jump_size)
      shifted = surface%strikes/factor
      allocate (left(nk))
      do k = 1, nk
         left(k) = min(max(count(surface%strikes <= shifted(k)), 1), nk - 1)
      end do
      allocate (slopes(nt, nk - 1), scaled_change(nt, nk))
      do k = 1, nk - 1
         slopes(:, k) = (surface%calls(:, k + 1) - surface%calls(:, k))/(surface%strikes(k + 1) - surface%strikes(k))
      end do
      do k = 1, nk
         scaled_change(:, k) = factor*(surface%calls(:, left(k)) - surface%calls(:, k)) + &
                               (surface%strikes(k) - factor*surface%strikes(left(k)))*slopes(:, left(k))
      end do
      do k = 1, nk
         values(:, k) = jump%intensity*(scaled_change(:, k) + expm1_exact(jump%jump_size)*surface%strikes(k)* &
                                        call_strike(:, k))
         outside(:, k) = shifted(k) < surface%strikes(1) .or. shifted(k) > surface%strikes(nk)
      end do
   end subroutine jump_adjustment

   !> positive variance buckets for PDE pricing on grid (default: first expiry's log(K/F));
   !> historical_endpoints reproduces the right-end volatility samples of version 2.18.0
   function dr_to_local_vol_surface(self, grid, historical_endpoints) result(s)
      class(dupire_result_t), intent(in) :: self
      type(grid1d_t), intent(in), optional :: grid
      logical, intent(in), optional :: historical_endpoints
      type(local_vol_surface_t) :: s
      type(grid1d_t) :: g
      real(dp), allocatable :: log_nodes(:, :), values(:, :)
      logical :: hist
      integer :: i, k
      hist = .false.
      if (present(historical_endpoints)) hist = historical_endpoints
      if (.not. all(self%valid_mask .or. self%repaired_mask)) &
         error stop 'invalid Dupire nodes require an explicit repair policy before pricing'
      if (.not. all(is_finite(self%local_volatility)) .or. any(self%local_volatility <= 0.0_dp)) &
         error stop 'pricing requires strictly positive finite local volatility at every node'
      associate (src => self%call_surface)
         allocate (log_nodes(size(src%times), size(src%strikes)))
         do i = 1, size(src%times)
            log_nodes(i, :) = log(src%strikes) - log(src%forwards(i))
         end do
         if (present(grid)) then
            g = grid
         else
            g = new_grid1d(log_nodes(1, :))
         end if
         if (.not. hist) then
            s = new_local_vol_surface(src%times, g, bucket_volatilities(self, g, log_nodes))
            return
         end if
         allocate (values(size(src%times), size(g%nodes)))
         do i = 1, size(src%times)
            do k = 1, size(g%nodes)
               values(i, k) = interp1(g%nodes(k), log_nodes(i, :), self%local_volatility(i, :))
            end do
         end do
         s = new_local_vol_surface(src%times, g, values)
      end associate
   end function dr_to_local_vol_surface

   !> exact deterministic variances if one Black volatility prices each entire slice
   function flat_black_buckets(source, log_strikes, durations, ok) result(variance)
      type(call_surface_t), intent(in) :: source
      real(dp), intent(in) :: log_strikes(:, :), durations(:)
      logical, intent(out) :: ok
      real(dp) :: variance(size(durations))
      real(dp), allocatable :: strikes(:), calls(:), d1(:)
      real(dp) :: total(size(durations)), intrinsic, sd, lo, hi, mid
      integer :: i, j, it
      ok = .false.
      variance = 0.0_dp
      do i = 1, size(durations)
         strikes = source%strikes/source%forwards(i)
         calls = source%calls(i, :)/source%discount_factors(i)/source%forwards(i)
         j = minloc(abs(log_strikes(i, :)), 1)
         intrinsic = max(1.0_dp - strikes(j), 0.0_dp)
         if (.not. (intrinsic < calls(j) .and. calls(j) < 1.0_dp)) return
         if (premium(40.0_dp) <= calls(j)) return
         lo = 0.0_dp; hi = 40.0_dp
         do it = 1, 200
            mid = 0.5_dp*(lo + hi)
            if (premium(mid) < calls(j)) then
               lo = mid
            else
               hi = mid
            end if
            if (hi - lo <= 1e-14_dp) exit
         end do
         sd = 0.5_dp*(lo + hi)
         d1 = -log_strikes(i, :)/sd + 0.5_dp*sd
         if (any(abs(ncdf_exact(d1) - strikes*ncdf_exact(d1 - sd) - calls) > 2e-14_dp)) return
         total(i) = sd**2
      end do
      variance = ([total(1), total(2:) - total(:size(total) - 1)])/durations
      ok = all(variance > 0.0_dp)
   contains
      real(dp) function premium(v)
         real(dp), intent(in) :: v
         real(dp) :: dd
         if (v == 0.0_dp) then
            premium = intrinsic
         else
            dd = -log_strikes(i, j)/v + 0.5_dp*v
            premium = ncdf_exact(dd) - strikes(j)*ncdf_exact(dd - v)
         end if
      end function premium
   end function flat_black_buckets

   !> sequential bucket-variance levels retaining the law at each maturity (_bucket_volatilities)
   function bucket_volatilities(res, grid, log_strikes) result(values)
      type(dupire_result_t), intent(in) :: res
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: log_strikes(:, :)
      real(dp), allocatable :: values(:, :)
      real(dp), allocatable :: durations(:), exact(:), profiles(:, :), density(:), spots(:), strikes(:), calls(:)
      real(dp), allocatable :: payoff(:), sorted(:)
      integer, allocatable :: quoted(:)
      type(grid1d_t) :: axis
      type(fixed_log_forward_jump_t) :: jump
      real(dp) :: floor, cap, short_sd, width, mean, strike, target, med
      logical :: has_jump, ok
      integer :: nt, i, k, anchor
      associate (src => res%call_surface)
         nt = size(src%times)
         durations = [src%times(1), src%times(2:) - src%times(:nt - 1)]
         floor = 0.0_dp; cap = huge(1.0_dp)
         if (res%has_repair_policy) then
            floor = res%repair_policy%variance_floor
            cap = res%repair_policy%variance_cap
         end if
         has_jump = res%has_jump
         if (has_jump) then
            jump = res%jump
            if (jump%intensity == 0.0_dp .or. jump%jump_size == 0.0_dp) has_jump = .false.
         end if
         allocate (values(nt, size(grid%nodes)))
         if (.not. has_jump .and. .not. any(res%repaired_mask)) then
            exact = flat_black_buckets(src, log_strikes, durations, ok)
            if (ok) then
               do i = 1, nt
                  values(i, :) = sqrt(min(max(exact(i), floor), cap))
               end do
               return
            end if
         end if
         allocate (profiles(nt, size(grid%nodes)))
         do i = 1, nt
            do k = 1, size(grid%nodes)
               profiles(i, k) = interp1(grid%nodes(k), log_strikes(i, :), res%local_variance(i, :))
            end do
         end do
         profiles(2:, :) = 0.5_dp*(profiles(:nt - 1, :) + profiles(2:, :))
         sorted = sort_values(profiles(1, :))
         if (mod(size(sorted), 2) == 1) then
            med = sorted(size(sorted)/2 + 1)
         else
            med = 0.5_dp*(sorted(size(sorted)/2) + sorted(size(sorted)/2 + 1))
         end if
         short_sd = sqrt(durations(1)*med)
         width = max(8.0_dp*sqrt(dot_product(durations, maxval(profiles, dim=2))), 1.25_dp*maxval(abs(log_strikes)), 0.25_dp)
         if (has_jump) then
            mean = src%times(nt)*jump%intensity*max(1.0_dp, exp(jump%jump_size))
            width = width + abs(jump_compensator(jump))*src%times(nt) + abs(jump%jump_size)*poisson_isf(1e-10_dp, mean)
         end if
         if (.not. is_finite(width) .or. width >= log(huge(1.0_dp))) &
            error stop 'Dupire bucket fit requires a representable log-forward domain'
         axis = grid1d_concentrated(-width, width, 401, 0.0_dp, max(short_sd, 1e-5_dp))
         spots = exp(axis%nodes)
         density = axis%project_delta(0.0_dp)
         do i = 1, nt
            strikes = src%strikes/src%forwards(i)
            calls = src%calls(i, :)/src%discount_factors(i)/src%forwards(i)
            quoted = pack([(k, k = 1, size(calls))], calls > max(1.0_dp - strikes, 0.0_dp) .and. calls < 1.0_dp)
            if (size(quoted) == 0) error stop 'no call with positive time value for a Dupire bucket'
            anchor = quoted(minloc(abs(log_strikes(i, quoted)), 1))
            strike = strikes(anchor)
            target = calls(anchor) - max(1.0_dp - strike, 0.0_dp)
            if (strike < 1.0_dp) then
               payoff = max(strike - spots, 0.0_dp)
            else
               payoff = max(spots - strike, 0.0_dp)
            end if
            call fit_bucket(grid, profiles(i, :), axis, density, axis%weights*payoff, target, durations(i), &
                            merge(192, 48, i == 1), has_jump, jump, floor, cap, values(i, :))
         end do
      end associate
   contains
      function sort_values(x) result(y)
         real(dp), intent(in) :: x(:)
         real(dp), allocatable :: y(:)
         real(dp) :: t
         integer :: a, b
         y = x
         do a = 2, size(y)
            t = y(a)
            b = a - 1
            do while (b >= 1)
               if (y(b) <= t) exit
               y(b + 1) = y(b)
               b = b - 1
            end do
            y(b + 1) = t
         end do
      end function sort_values
   end function bucket_volatilities

   !> fit the level of one scaled variance profile to one call by the forward operator
   !> (implicit Euler, with half-step jump translations), advancing density in place
   subroutine fit_bucket(grid, profile, axis, density, weights, target, duration, steps, has_jump, jump, floor, cap, vol)
      type(grid1d_t), intent(in) :: grid, axis
      real(dp), intent(in) :: profile(:), weights(:), target, duration, floor, cap
      real(dp), intent(inout) :: density(:)
      integer, intent(in) :: steps
      logical, intent(in) :: has_jump
      type(fixed_log_forward_jump_t), intent(in) :: jump
      real(dp), intent(out) :: vol(:)
      type(forward_translation_t) :: translation
      real(dp) :: dt, scale, saturated, upper, upper_error, previous_error, a, b, fa, fb, c, fc
      real(dp), allocatable :: state(:)
      integer :: it
      dt = duration/steps
      if (has_jump) translation = build_forward_translation(axis, jump%intensity, jump%jump_size, 0.5_dp*dt)
      if (residual(0.0_dp) >= 0.0_dp) then
         if (floor == 0.0_dp) error stop 'no positive diffusion variance fits the Dupire call'
         scale = 0.0_dp
      else
         saturated = cap/minval(profile)
         upper = min(1.0_dp, saturated)
         upper_error = residual(upper)
         do while (upper_error < 0.0_dp .and. upper < saturated)
            upper = min(2.0_dp*upper, saturated)
            if (.not. is_finite(upper)) error stop 'could not bracket Dupire bucket variance'
            previous_error = upper_error
            upper_error = residual(upper)
            if (.not. is_finite(saturated) .and. upper*minval(profile)*duration > (maxval(axis%nodes) - minval(axis%nodes))**2 &
                .and. upper_error <= previous_error) error stop 'could not fit the call inside the pricing domain'
         end do
         if (upper_error <= 0.0_dp) then
            scale = upper
         else
            ! Brent-style safeguarded secant on [0, upper], xtol 1e-12
            a = 0.0_dp; b = upper
            fa = residual(a); fb = upper_error
            do it = 1, 200
               c = b - fb*(b - a)/(fb - fa)
               if (.not. (c > min(a, b) .and. c < max(a, b))) c = 0.5_dp*(a + b)
               fc = residual(c)
               if (fc == 0.0_dp) then
                  a = c; b = c
                  exit
               end if
               if (fc*fb < 0.0_dp) then
                  a = b; fa = fb
               else
                  fa = 0.5_dp*fa
               end if
               b = c; fb = fc
               if (abs(b - a) <= 1e-12_dp + 4.0_dp*epsilon(1.0_dp)*abs(b)) exit
            end do
            scale = b
         end if
      end if
      vol = sqrt(min(max(scale*profile, floor), cap))
      state = propagate(scale)
      density = state
   contains
      function propagate(sc) result(st)
         real(dp), intent(in) :: sc
         real(dp), allocatable :: st(:), v(:)
         type(pde1d_coefficients_t) :: coeff
         type(operator1d_t) :: op
         type(tridiag_t) :: m
         real(dp) :: col(size(density), 1)
         integer :: k, s
         v = sqrt(min(max(sc*profile, floor), cap))
         allocate (coeff%variance(size(axis%nodes)), coeff%drift(size(axis%nodes)), coeff%discount(size(axis%nodes)))
         do k = 1, size(axis%nodes)
            coeff%variance(k) = 0.5_dp*interp1(axis%nodes(k), grid%nodes, v)**2
         end do
         coeff%drift = -coeff%variance
         if (has_jump) coeff%drift = coeff%drift + jump_compensator(jump)
         coeff%discount = 0.0_dp
         op = build_operator1d(axis, coeff, pair_natural())
         m = op%implicit_matrix(PDE_FORWARD, dt, 1.0_dp)
         st = density
         do s = 1, steps
            if (has_jump) then
               col(:, 1) = st
               col = translation%apply(col)
               st = col(:, 1)
            end if
            st = m%solve(st)
            if (has_jump) then
               col(:, 1) = st
               col = translation%apply(col)
               st = col(:, 1)
            end if
         end do
      end function propagate

      real(dp) function residual(sc)
         real(dp), intent(in) :: sc
         residual = dot_product(weights, propagate(sc)) - target
      end function residual
   end subroutine fit_bucket

   ! ---------------------------------------------------------------- call-slice checks

   !> bounds, vertical spreads, convexity and nonnegative divided-difference density of a
   !> discounted call slice on increasing strikes (check_call_slice)
   function check_call_slice(strikes, calls, forward, discount, tolerance, density_tolerance) result(checks)
      real(dp), intent(in) :: strikes(:), calls(:), forward, discount
      real(dp), intent(in), optional :: tolerance, density_tolerance
      type(surface_check_t) :: checks(4)
      real(dp), allocatable :: bounds(:), slopes(:), vertical(:), convex(:), density(:)
      real(dp) :: tol, dtol
      integer :: n
      tol = 1e-10_dp; dtol = 1e-10_dp
      if (present(tolerance)) tol = tolerance
      if (present(density_tolerance)) dtol = density_tolerance
      n = size(strikes)
      bounds = min(calls - discount*max(forward - strikes, 0.0_dp), discount*forward - calls)/(discount*forward)
      slopes = (calls(2:) - calls(:n - 1))/(strikes(2:) - strikes(:n - 1))
      vertical = min(-slopes, slopes + discount)/discount
      convex = (slopes(2:) - slopes(:n - 2))/discount
      density = 2.0_dp*(slopes(2:) - slopes(:n - 2))/(strikes(3:) - strikes(:n - 2))/discount
      checks(1) = one_check('call_bounds', bounds, tol)
      checks(2) = one_check('vertical_spread', vertical, tol)
      checks(3) = one_check('convexity', convex, tol)
      checks(4) = one_check('density_nonnegative', density, dtol)
   contains
      type(surface_check_t) function one_check(name, margins, t) result(c)
         character(len=*), intent(in) :: name
         real(dp), intent(in) :: margins(:), t
         logical :: fin(size(margins))
         c%check_id = name
         fin = is_finite(margins)
         if (count(fin) == 0) then
            c%status = 'not_checked'
            c%value = nan()
            return
         end if
         c%value = minval(margins, mask=fin)
         c%location = minloc(margins, 1, mask=fin)
         if (c%value < -t) then
            c%status = 'fail'
         else if (.not. all(fin)) then
            c%status = 'not_checked'
         else
            c%status = 'pass'
         end if
      end function one_check
   end function check_call_slice

   ! ---------------------------------------------------------------- sparse local volatility

   function sparse_residual(self, x) result(r)
      class(sparse_residual_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: r(:)
      type(vec_t), allocatable :: p(:)
      p = self%pricer%price_chain(self%chain, new_local_vol_surface([self%t], self%space, reshape(x, [1, size(x)])), &
                                  time_grid=self%mesh)
      r = (p(1)%v - self%targets)/self%vegas
   end function sparse_residual

   !> fit the 80/90/100/110/120% spot strikes of one six-month chain (mid Black IVs) with a
   !> time-homogeneous local-volatility row on log(K/F), weekly steps and a final stub
   function fit_sparse_local_vol(chain, spot, grid_size, log_width) result(fit)
      type(option_chain_t), intent(in) :: chain
      real(dp), intent(in) :: spot
      integer, intent(in), optional :: grid_size
      real(dp), intent(in), optional :: log_width
      type(sparse_local_vol_fit_t) :: fit
      type(sparse_residual_t) :: fn
      type(least_squares_result_t) :: opt
      type(local_vol_pde_pricer_t) :: fine
      type(local_vol_pde_result_t) :: base, detail
      type(surface_check_t) :: checks(4)
      type(vec_t), allocatable :: mids(:)
      real(dp), allocatable :: strikes(:), k(:), iv(:), calls(:), fine_mesh(:)
      character(len=2), allocatable :: kinds(:)
      real(dp) :: t, forward, width
      integer :: n_grid, i
      n_grid = 401; width = 2.0_dp
      if (present(grid_size)) n_grid = grid_size
      if (present(log_width)) width = log_width
      if (size(chain%ttms) /= 1 .or. .not. is_finite(spot) .or. spot <= 0.0_dp) &
         error stop 'require a single six-month expiry and positive spot'
      t = chain%ttms(1)
      if (.not. (0.45_dp <= t .and. t <= 0.55_dp)) error stop 'expected a six-month tenor in years'
      forward = chain%forwards(1)
      strikes = chain%strikes_ttms(1)%v
      if (size(strikes) /= 5) error stop 'expected ordered strikes at 80/90/100/110/120 percent of spot'
      if (any(abs(strikes/spot - [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp]) > 1e-8_dp)) &
         error stop 'expected ordered strikes at 80/90/100/110/120 percent of spot'
      mids = chain%get_mid_vols()
      iv = mids(1)%v
      if (size(iv) /= 5 .or. .not. all(is_finite(iv)) .or. any(iv <= 0.0_dp)) &
         error stop 'five finite positive decimal Black IVs are required'
      if (n_grid < 31 .or. mod(n_grid, 2) /= 1 .or. .not. is_finite(width) .or. width <= 0.0_dp) &
         error stop 'use an odd solver grid >= 31 with positive log_width'
      k = strikes/forward
      if (maxval(abs(log(k))) >= width) error stop 'strikes must lie inside the PDE domain'
      allocate (kinds(5))
      kinds = merge('P ', 'C ', k < 1.0_dp)
      fn%targets = bsm_slice_prices(t, 1.0_dp, k, iv, kinds)
      calls = fn%targets + merge(1.0_dp - k, 0.0_dp, kinds == 'P ')
      checks = check_call_slice(k, calls, 1.0_dp, 1.0_dp)
      if (any(checks%status == 'fail')) error stop 'input call arbitrage in the sparse local-vol quotes'
      fn%vegas = bsm_slice_vegas(t, 1.0_dp, k, iv)
      if (.not. all(is_finite(fn%vegas)) .or. any(fn%vegas <= 1e-12_dp)) error stop 'insufficient Black vega at a fitted strike'
      fn%chain = new_option_chain([t], [1.0_dp], [vec_t(k)], [cvec_from(kinds)], ids=['6M'], discfactors=[1.0_dp])
      fn%space = new_grid1d(log(k))
      fn%t = t
      fn%mesh = week_mesh(t, 7.0_dp/365.0_dp)
      fn%pricer%grid = grid1d_uniform(-width, width, n_grid)
      fn%pricer%has_grid = .true.
      opt = least_squares(fn, min(max(iv, 0.01_dp), 2.0_dp), [(0.01_dp, i = 1, 5)], [(2.0_dp, i = 1, 5)], &
                          ftol=1e-11_dp, xtol=1e-11_dp, gtol=1e-11_dp)
      fit%surface = new_local_vol_surface([t], fn%space, reshape(opt%x, [1, 5]))
      base = fn%pricer%price_chain_detailed(fn%chain, fit%surface, time_grid=fn%mesh)
      fine%grid = grid1d_uniform(-width, width, 2*n_grid - 1)
      fine%has_grid = .true.
      fine_mesh = week_mesh(t, 7.0_dp/1460.0_dp)
      detail = fine%price_chain_detailed(fn%chain, fit%surface, time_grid=fine_mesh)
      fit%time_grid = fn%mesh
      fit%residual_iv_bp = 1e4_dp*(base%implied_vols(1)%v - iv)
      fit%refined_iv_bp = 1e4_dp*(detail%implied_vols(1)%v - iv)
      fit%condition_number = condition_number(opt%jac)
      fit%active_bounds = opt%active_mask
      fit%density_diagnostics = detail%expiries(1)
      fit%status = 'ok'
      if (.not. opt%success .or. .not. all(is_finite(fit%residual_iv_bp)) .or. maxval(abs(fit%residual_iv_bp)) > 1.0_dp) then
         fit%status = 'fit_failed'
      else if (any(opt%active_mask /= 0) .or. fit%condition_number > 1e8_dp) then
         fit%status = 'ill_conditioned'
      else if (.not. all(is_finite(fit%refined_iv_bp)) .or. maxval(abs(fit%refined_iv_bp)) > 5.0_dp) then
         fit%status = 'refinement_failed'
      end if
      fit%grid_size = n_grid
      fit%log_width = width
      fit%spot = spot
      fit%native_forward = forward
      fit%native_discount = chain%discfactors(1)
   contains
      function week_mesh(tt, h) result(m)
         real(dp), intent(in) :: tt, h
         real(dp), allocatable :: m(:)
         integer :: j, nn
         nn = ceiling(tt/h)
         m = [(j*h, j = 0, nn - 1)]
         m = pack(m, m < tt)
         m = [m, tt]
      end function week_mesh
      function cvec_from(c) result(cv)
         use svm_utils, only: cvec_t
         character(len=*), intent(in) :: c(:)
         type(cvec_t) :: cv
         allocate (cv%v(size(c)))
         cv%v = c
      end function cvec_from
   end function fit_sparse_local_vol

end module svm_dupire
