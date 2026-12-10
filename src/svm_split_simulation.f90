!> Split-step Monte Carlo for the rough log-normal Volterra model with the Markovian kernel
!> K^N(t) = sum_i w_i exp(-x_i t): sigma^N = sum_i w_i sigma^(i) with factors
!>
!>    d sigma^(i) = -x_i (sigma^(i) - sigma0 / w_bar) dt + (kappa1 + kappa2 sigma^N)(theta - sigma^N) dt
!>                  + vartheta sigma^N dW^sigma,
!>
!> advanced by the Strang splitting D(h/2) o S(h) o D(h/2) of the drift ODE (Runge-Kutta 4)
!> and the exact geometric diffusion of sigma^N; the price step recovers J = int sigma dW^sigma.
!>
!> Translates models/rough_logsv/split_simulation.py: the legacy combined scheme
!> (drift_ode_solve, drift_ode_solve2, drift_ode_solve3, diffus_sde_solve_f64,
!> drift_diffus_strand_f64, log_spot_full_solve2_f64, log_spot_full_combined) and the checked
!> scheme with exponential-implicit retries and counted floors (simulate_split_step), plus the
!> rough chain pricers of pricers/logsv_pricer.py (rough_logsv_mc_chain_pricer_fixed_randoms,
!> rough_logsv_mc_chain_pricer_split_step). The float32 variants are not translated: the same
!> scheme runs in double precision. drift_ode_solve3 evaluates exp(A h) and A^-1 with the
!> general matrix exponential instead of the closed forms of expm.py. Kernel nodes and weights
!> are common to all paths; factor arrays are (n_factors, n_paths) and normals (n_steps, n_paths).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_split_simulation
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, expm, mat_inv
   use svm_option_chain, only: option_chain_t
   use svm_mc_payoffs, only: compute_mc_vars_payoff, compute_conditional_mc_payoff
   use svm_rough_kernel, only: STEP_RULE_CONSTANT
   implicit none
   private

   !> SplitStepPaths
   type, public :: split_step_paths_t
      real(dp), allocatable :: log_spot(:), factors(:, :), qvar(:), jump(:)
      integer :: n_fallback = 0, n_floor = 0
   end type split_step_paths_t

   public :: drift_ode_solve, drift_ode_solve2, drift_ode_solve3, diffus_sde_solve, drift_diffus_strand
   public :: log_spot_full_combined, drift_ode_solve_exp_implicit, simulate_split_step
   public :: rough_logsv_mc_chain_pricer_fixed_randoms, rough_logsv_mc_chain_pricer_split_step

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   !> drift rate -x_i (z_i - v0_i) + (kappa1 + kappa2 z^N)(theta - z^N) per factor and path
   function drift_rate(nodes, v0, theta, kappa1, kappa2, z, weights) result(s)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, z(:, :), weights(:)
      real(dp) :: s(size(z, 1), size(z, 2))
      real(dp) :: zw(size(z, 2))
      integer :: i
      zw = matmul(weights, z)
      do i = 1, size(z, 1)
         s(i, :) = -nodes(i)*(z(i, :) - v0(i)) + (kappa1 + kappa2*zw)*(theta - zw)
      end do
   end function drift_rate

   !> drift map D_h by one explicit midpoint (Runge-Kutta 2) step
   function drift_ode_solve(nodes, v0, theta, kappa1, kappa2, z0, weights, h) result(z)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, z0(:, :), weights(:), h
      real(dp) :: z(size(z0, 1), size(z0, 2))
      z = z0 + 0.5_dp*h*drift_rate(nodes, v0, theta, kappa1, kappa2, z0, weights)
      z = z0 + h*drift_rate(nodes, v0, theta, kappa1, kappa2, z, weights)
   end function drift_ode_solve

   !> drift map D_h by one classical Runge-Kutta 4 step (the default drift step)
   function drift_ode_solve2(nodes, v0, theta, kappa1, kappa2, z0, weights, h) result(z)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, z0(:, :), weights(:), h
      real(dp) :: z(size(z0, 1), size(z0, 2))
      real(dp), dimension(size(z0, 1), size(z0, 2)) :: s1, s2, s3, s4
      s1 = drift_rate(nodes, v0, theta, kappa1, kappa2, z0, weights)
      s2 = drift_rate(nodes, v0, theta, kappa1, kappa2, z0 + 0.5_dp*h*s1, weights)
      s3 = drift_rate(nodes, v0, theta, kappa1, kappa2, z0 + 0.5_dp*h*s2, weights)
      s4 = drift_rate(nodes, v0, theta, kappa1, kappa2, z0 + h*s3, weights)
      z = z0 + (h/6.0_dp)*(s1 + 2.0_dp*s2 + 2.0_dp*s3 + s4)
   end function drift_ode_solve2

   !> drift map D_h in closed form with kappa1 + kappa2 z^N frozen at the start of the step
   function drift_ode_solve3(nodes, v0, theta, kappa1, kappa2, z0, weights, h) result(z)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, z0(:, :), weights(:), h
      real(dp) :: z(size(z0, 1), size(z0, 2))
      real(dp) :: a(size(nodes), size(nodes)), e(size(nodes), size(nodes)), b(size(nodes)), kappa, zw
      real(dp) :: eye(size(nodes), size(nodes))
      integer :: n, p, i
      n = size(nodes)
      eye = 0.0_dp
      do i = 1, n
         eye(i, i) = 1.0_dp
      end do
      do p = 1, size(z0, 2)
         zw = dot_product(weights, z0(:, p))
         kappa = kappa1 + kappa2*zw
         do i = 1, n
            a(i, :) = -kappa*weights
            a(i, i) = a(i, i) - nodes(i)
         end do
         b = kappa*theta + nodes*v0
         e = expm(a*h)
         z(:, p) = matmul(e, z0(:, p)) + matmul(matmul(mat_inv(a), e - eye), b)
      end do
   end function drift_ode_solve3

   !> diffusion map S_h: sigma^N is geometric with volatility vartheta w_bar; every factor
   !> receives the same increment
   function diffus_sde_solve(y0, weights, volvol, h, z) result(y)
      real(dp), intent(in) :: y0(:, :), weights(:), volvol, h, z(:)
      real(dp) :: y(size(y0, 1), size(y0, 2))
      real(dp) :: w_sum, vv, yw(size(y0, 2)), yh(size(y0, 2))
      integer :: i
      w_sum = sum(weights)
      vv = volvol*w_sum
      yw = matmul(weights, y0)
      yh = yw*exp(-0.5_dp*vv**2*h + vv*z*sqrt(h))
      do i = 1, size(y0, 1)
         y(i, :) = y0(i, :) + (yh - yw)/w_sum
      end do
   end function diffus_sde_solve

   !> one volatility step D(h/2) o S(h) o D(h/2)
   function drift_diffus_strand(nodes, v0, theta, kappa1, kappa2, volvol, v_init, weights, h, z) result(v)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, volvol, v_init(:, :), weights(:), h, z(:)
      real(dp) :: v(size(v_init, 1), size(v_init, 2))
      v = drift_ode_solve2(nodes, v0, theta, kappa1, kappa2, v_init, weights, 0.5_dp*h)
      v = diffus_sde_solve(v, weights, volvol, h, z)
      v = drift_ode_solve2(nodes, v0, theta, kappa1, kappa2, v, weights, 0.5_dp*h)
   end function drift_diffus_strand

   !> legacy combined scheme on a uniform grid: log S_T, factors at T and I_T
   subroutine log_spot_full_combined(nodes, weights, v0, theta, kappa1, kappa2, log_s0, v_init, rho, volvol, timegrid, &
                                     z0, z1, log_spot, vol, qvar)
      real(dp), intent(in) :: nodes(:), weights(:), v0(:), theta, kappa1, kappa2, log_s0, v_init(:, :), rho, volvol
      real(dp), intent(in) :: timegrid(:), z0(:, :), z1(:, :)
      real(dp), allocatable, intent(out) :: log_spot(:), vol(:, :), qvar(:)
      real(dp), allocatable :: vol_h(:, :), vw(:), volw_h(:), wlv(:), wlvh(:), term1(:), term2(:)
      real(dp) :: h, w_inv, wlv0, rho_comp
      integer :: step, np, p
      h = timegrid(2) - timegrid(1)
      np = size(v_init, 2)
      vol = v_init
      allocate (log_spot(np), qvar(np))
      log_spot = log_s0
      qvar = 0.0_dp
      w_inv = 1.0_dp/sum(weights)
      wlv0 = dot_product(weights*nodes, v0)
      rho_comp = sqrt(1.0_dp - rho*rho)
      do step = 1, size(timegrid) - 1
         vol_h = drift_diffus_strand(nodes, v0, theta, kappa1, kappa2, volvol, vol, weights, h, z0(step, :))
         volw_h = matmul(weights, vol_h)
         do p = 1, np
            if (volw_h(p) /= volw_h(p) .or. volw_h(p) <= 0.0_dp) vol_h(:, p) = 1e-6_dp
         end do
         vw = matmul(weights, vol)
         volw_h = matmul(weights, vol_h)
         wlv = matmul(weights*nodes, vol)
         wlvh = matmul(weights*nodes, vol_h)
         term1 = 1.0_dp/volvol*(((volw_h - vw)/h + 0.5_dp*wlv + 0.5_dp*wlvh - wlv0)*w_inv - kappa1*theta + &
                                (kappa1 - kappa2*theta)*(0.5_dp*vw + 0.5_dp*volw_h) + &
                                kappa2*(0.5_dp*vw**2 + 0.5_dp*volw_h**2))*h
         term2 = 0.5_dp*h*vw**2 + 0.5_dp*h*volw_h**2
         log_spot = log_spot - 0.5_dp*term2 + rho*term1 + rho_comp*sqrt(term2)*z1(step, :)
         qvar = qvar + 0.5_dp*h*(vw*vw + volw_h*volw_h)
         vol = vol_h
      end do
   end subroutine log_spot_full_combined

   ! ---------------------------------------------------------------- checked scheme

   !> finite factors and strictly positive aggregate volatility per path
   function valid_paths(factors, weights) result(valid)
      real(dp), intent(in) :: factors(:, :), weights(:)
      logical :: valid(size(factors, 2))
      real(dp) :: sigma
      integer :: p
      do p = 1, size(factors, 2)
         sigma = dot_product(weights, factors(:, p))
         valid(p) = all(is_finite(factors(:, p))) .and. is_finite(sigma) .and. sigma > 0.0_dp
      end do
   end function valid_paths

   !> Runge-Kutta 4 drift with checks on every stage; invalid paths become NaN
   function drift_rk4_checked(nodes, v0, theta, kappa1, kappa2, factors, weights, h) result(r)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, factors(:, :), weights(:), h
      real(dp) :: r(size(factors, 1), size(factors, 2))
      real(dp), dimension(size(factors, 1), size(factors, 2)) :: s1, s2, s3, s4, stage
      logical :: valid(size(factors, 2))
      integer :: p
      valid = valid_paths(factors, weights)
      s1 = drift_rate(nodes, v0, theta, kappa1, kappa2, factors, weights)
      stage = factors + 0.5_dp*h*s1
      valid = valid .and. valid_paths(stage, weights)
      s2 = drift_rate(nodes, v0, theta, kappa1, kappa2, stage, weights)
      stage = factors + 0.5_dp*h*s2
      valid = valid .and. valid_paths(stage, weights)
      s3 = drift_rate(nodes, v0, theta, kappa1, kappa2, stage, weights)
      stage = factors + h*s3
      valid = valid .and. valid_paths(stage, weights)
      s4 = drift_rate(nodes, v0, theta, kappa1, kappa2, stage, weights)
      r = factors + (h/6.0_dp)*(s1 + 2.0_dp*s2 + 2.0_dp*s3 + s4)
      valid = valid .and. valid_paths(r, weights)
      do p = 1, size(r, 2)
         if (.not. valid(p)) r(:, p) = nan()
      end do
   end function drift_rk4_checked

   !> exact factor decay and an implicit common quadratic drift (stable positive root)
   function drift_ode_solve_exp_implicit(nodes, v0, theta, kappa1, kappa2, z0, weights, h) result(r)
      real(dp), intent(in) :: nodes(:), v0(:), theta, kappa1, kappa2, z0(:, :), weights(:), h
      real(dp) :: r(size(z0, 1), size(z0, 2))
      real(dp) :: decay(size(nodes)), hphi(size(nodes)), decayed(size(z0, 1)), a_sum, b_sum
      real(dp) :: qa, qb, qd, scale, a, b, d, radical, denominator, sigma, common
      integer :: i, p
      decay = exp(-nodes*h)
      do i = 1, size(nodes)
         if (nodes(i) > 0.0_dp) then
            hphi(i) = -expm1_(-nodes(i)*h)/nodes(i)
         else
            hphi(i) = h
         end if
      end do
      b_sum = dot_product(weights, hphi)
      do p = 1, size(z0, 2)
         decayed = v0 + decay*(z0(:, p) - v0)
         a_sum = dot_product(weights, decayed)
         qa = b_sum*kappa2
         qb = 1.0_dp + b_sum*(kappa1 - kappa2*theta)
         qd = a_sum + b_sum*kappa1*theta
         if (.not. (is_finite(qa) .and. is_finite(qb) .and. is_finite(qd) .and. qd > 0.0_dp)) then
            r(:, p) = nan()
            cycle
         end if
         if (qa == 0.0_dp) then
            sigma = qd/qb
         else
            scale = max(qa, abs(qb), qd)
            a = qa/scale; b = qb/scale; d = qd/scale
            radical = sqrt(b*b + 4.0_dp*a*d)
            if (b >= 0.0_dp) then
               denominator = b + radical
               sigma = nan()
               if (denominator > 0.0_dp) sigma = 2.0_dp*d/denominator
            else
               sigma = nan()
               if (a > 0.0_dp) sigma = (-b + radical)/(2.0_dp*a)
            end if
         end if
         common = 0.0_dp
         if (b_sum > 0.0_dp) common = (sigma - a_sum)/b_sum
         r(:, p) = decayed + hphi*common
      end do
   end function drift_ode_solve_exp_implicit

   pure real(dp) function expm1_(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = exp(x)
      if (u == 1.0_dp) then
         expm1_ = x
      else if (u - 1.0_dp == -1.0_dp) then
         expm1_ = -1.0_dp
      else
         expm1_ = (u - 1.0_dp)*x/log(u)
      end if
   end function expm1_

   !> candidate volatility step, its exact diffusion integral and validity per path
   subroutine volatility_move(nodes, weights, v0, theta, kappa1, kappa2, factors, vartheta, h, z0, implicit, result, jump, &
                              valid)
      real(dp), intent(in) :: nodes(:), weights(:), v0(:), theta, kappa1, kappa2, factors(:, :), vartheta, h, z0(:)
      logical, intent(in) :: implicit
      real(dp), intent(out) :: result(:, :), jump(:)
      logical, intent(out) :: valid(:)
      real(dp) :: before(size(factors, 1), size(factors, 2)), after(size(factors, 1), size(factors, 2))
      real(dp) :: w_sum, sigma, vt, driver, exponent, increment, ratio
      integer :: p
      if (implicit) then
         before = drift_ode_solve_exp_implicit(nodes, v0, theta, kappa1, kappa2, factors, weights, 0.5_dp*h)
      else
         before = drift_rk4_checked(nodes, v0, theta, kappa1, kappa2, factors, weights, 0.5_dp*h)
      end if
      valid = valid_paths(before, weights)
      w_sum = sum(weights)
      after = before
      do p = 1, size(factors, 2)
         sigma = dot_product(weights, before(:, p))
         vt = vartheta*w_sum
         driver = sqrt(h)*z0(p) - 0.5_dp*vt*h
         exponent = vt*driver
         increment = expm1_(exponent)
         ratio = 1.0_dp
         if (exponent /= 0.0_dp) ratio = increment/exponent
         jump(p) = sigma*driver*ratio
         after(:, p) = after(:, p) + sigma*increment/w_sum
         valid(p) = valid(p) .and. is_finite(jump(p))
      end do
      valid = valid .and. valid_paths(after, weights)
      if (implicit) then
         result = drift_ode_solve_exp_implicit(nodes, v0, theta, kappa1, kappa2, after, weights, 0.5_dp*h)
      else
         result = drift_rk4_checked(nodes, v0, theta, kappa1, kappa2, after, weights, 0.5_dp*h)
      end if
      valid = valid .and. valid_paths(result, weights)
   end subroutine volatility_move

   !> one checked split step; invalid paths are retried with the exponential-implicit drift and
   !> the same randoms, and floored at aggregate volatility 1e-6 if that also fails
   subroutine split_step(nodes, weights, v0, theta, kappa1, kappa2, log_s, factors, qvar, jump_sum, rho, vartheta, h, z0, &
                         z1, n_redo, n_floor)
      real(dp), intent(in) :: nodes(:), weights(:), v0(:), theta, kappa1, kappa2, rho, vartheta, h, z0(:), z1(:)
      real(dp), intent(inout) :: log_s(:), factors(:, :), qvar(:), jump_sum(:)
      integer, intent(out) :: n_redo, n_floor
      real(dp) :: result(size(factors, 1), size(factors, 2)), jump(size(factors, 2)), variance(size(factors, 2))
      real(dp) :: init_sigma(size(factors, 2)), end_sigma
      real(dp), allocatable :: rr(:, :), rj(:)
      logical :: valid(size(factors, 2))
      logical, allocatable :: rv(:)
      integer, allocatable :: idx(:)
      integer :: k, p
      call volatility_move(nodes, weights, v0, theta, kappa1, kappa2, factors, vartheta, h, z0, .false., result, jump, valid)
      init_sigma = matmul(weights, factors)
      variance = 0.5_dp*h*(init_sigma**2 + matmul(weights, result)**2)
      valid = valid .and. is_finite(variance)
      idx = pack([(k, k = 1, size(valid))], .not. valid)
      n_redo = size(idx)
      n_floor = 0
      if (n_redo > 0) then
         allocate (rr(size(factors, 1), n_redo), rj(n_redo), rv(n_redo))
         call volatility_move(nodes, weights, v0, theta, kappa1, kappa2, factors(:, idx), vartheta, h, z0(idx), .true., &
                              rr, rj, rv)
         do k = 1, n_redo
            p = idx(k)
            end_sigma = dot_product(weights, rr(:, k))
            if (rv(k) .and. is_finite(0.5_dp*h*(init_sigma(p)**2 + end_sigma**2))) then
               result(:, p) = rr(:, k)
               jump(p) = rj(k)
               variance(p) = 0.5_dp*h*(init_sigma(p)**2 + end_sigma**2)
            else
               result(:, p) = 1e-6_dp/sum(weights)
               jump(p) = 1e-6_dp*sqrt(h)*z0(p)
               variance(p) = 1e-12_dp*h
               n_floor = n_floor + 1
            end if
         end do
      end if
      log_s = log_s - 0.5_dp*variance + rho*jump + sqrt(1.0_dp - rho*rho)*sqrt(variance)*z1
      factors = result
      qvar = qvar + variance
      jump_sum = jump_sum + jump
   end subroutine split_step

   !> SplitStepPaths of the checked scheme on a uniform grid from zero
   function simulate_split_step(nodes, weights, v0, theta, kappa1, kappa2, log_s0, factors_init, rho, vartheta, timegrid, &
                                z0, z1) result(res)
      real(dp), intent(in) :: nodes(:), weights(:), v0(:), theta, kappa1, kappa2, log_s0, factors_init(:, :), rho, vartheta
      real(dp), intent(in) :: timegrid(:), z0(:, :), z1(:, :)
      type(split_step_paths_t) :: res
      real(dp) :: h
      integer :: step, np, nr, nf
      np = size(factors_init, 2)
      if (size(nodes) /= size(weights) .or. size(v0) /= size(nodes) .or. size(factors_init, 1) /= size(nodes)) &
         error stop 'factor arrays must share shape (n_factors, nb_path)'
      if (any(nodes < 0.0_dp) .or. any(weights < 0.0_dp) .or. sum(weights) <= 0.0_dp) &
         error stop 'nodes and weights must be nonnegative with a positive sum'
      if (any(matmul(weights, factors_init) <= 0.0_dp)) error stop 'initial aggregate volatility must be positive'
      if (theta < 0.0_dp .or. kappa1 < 0.0_dp .or. kappa2 < 0.0_dp .or. vartheta < 0.0_dp .or. abs(rho) > 1.0_dp) &
         error stop 'model parameters must be finite, speeds/levels nonnegative, and abs(rho)<=1'
      if (size(timegrid) < 2 .or. timegrid(1) /= 0.0_dp) error stop 'timegrid must start at zero and have two points'
      h = timegrid(2) - timegrid(1)
      if (any(timegrid(2:) - timegrid(:size(timegrid) - 1) <= 0.0_dp) .or. &
          any(abs(timegrid(2:) - timegrid(:size(timegrid) - 1) - h) > 1e-10_dp*h)) &
         error stop 'timegrid must be strictly increasing and uniform'
      if (size(z0, 1) < size(timegrid) - 1 .or. size(z0, 2) /= np .or. any(shape(z1) /= shape(z0))) &
         error stop 'Z0 and Z1 must have shape (n_steps, nb_path)'
      res%factors = factors_init
      allocate (res%log_spot(np), res%qvar(np), res%jump(np))
      res%log_spot = log_s0
      res%qvar = 0.0_dp
      res%jump = 0.0_dp
      do step = 1, size(timegrid) - 1
         call split_step(nodes, weights, v0, theta, kappa1, kappa2, res%log_spot, res%factors, res%qvar, res%jump, rho, &
                         vartheta, h, z0(step, :), z1(step, :), nr, nf)
         res%n_fallback = res%n_fallback + nr
         res%n_floor = res%n_floor + nf
      end do
      if (.not. all(is_finite(res%log_spot)) .or. .not. all(is_finite(res%qvar)) .or. .not. all(is_finite(res%jump))) &
         error stop 'split-step simulation accumulated nonfinite outputs'
   end function simulate_split_step

   ! ---------------------------------------------------------------- chain pricers

   !> legacy rough chain prices with caller-supplied normals; timegrids(i)%v runs from 0 to ttm i
   subroutine rough_logsv_mc_chain_pricer_fixed_randoms(chain, z0, z1, sigma0, theta, kappa1, kappa2, beta, orthog_vol, &
                                                        weights, nodes, timegrids, prices, stderrs)
      type(option_chain_t), intent(in) :: chain
      real(dp), intent(in) :: z0(:, :), z1(:, :), sigma0, theta, kappa1, kappa2, beta, orthog_vol, weights(:), nodes(:)
      type(vec_t), intent(in) :: timegrids(:)
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      real(dp), allocatable :: v0(:), v_init(:, :), log_spot(:), vol(:, :), qvar(:)
      real(dp) :: volvol, rho
      integer :: i, nsteps, np, m
      np = size(z0, 2)
      v0 = [(sigma0/sum(weights), i = 1, size(weights))]
      allocate (v_init(size(weights), np))
      do i = 1, np
         v_init(:, i) = v0
      end do
      volvol = sqrt(beta**2 + orthog_vol**2)
      rho = beta/volvol
      allocate (prices(size(chain%ttms)), stderrs(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         nsteps = size(timegrids(i)%v) - 1
         call log_spot_full_combined(nodes, weights, v0, theta, kappa1, kappa2, 0.0_dp, v_init, rho, volvol, &
                                     timegrids(i)%v, z0(1:nsteps, :), z1(1:nsteps, :), log_spot, vol, qvar)
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_mc_vars_payoff(log_spot, qvar, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                     chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i))
      end do
   end subroutine rough_logsv_mc_chain_pricer_fixed_randoms

   !> checked split-step chain prices: conditional Black prices with forward F exp(rho J - rho^2 I/2)
   !> and variance (1 - rho^2) I (is_conditional_mc), else payoffs on the simulated spots;
   !> n_floor reports floored path-steps and step_ratio the largest w_bar vartheta sqrt(h)
   subroutine rough_logsv_mc_chain_pricer_split_step(chain, z0, z1, sigma0, theta, kappa1, kappa2, beta, orthog_vol, &
                                                     weights, nodes, timegrids, prices, stderrs, is_conditional_mc, &
                                                     n_floor, step_ratio)
      type(option_chain_t), intent(in) :: chain
      real(dp), intent(in) :: z0(:, :), z1(:, :), sigma0, theta, kappa1, kappa2, beta, orthog_vol, weights(:), nodes(:)
      type(vec_t), intent(in) :: timegrids(:)
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      logical, intent(in), optional :: is_conditional_mc
      integer, intent(out), optional :: n_floor
      real(dp), intent(out), optional :: step_ratio
      type(split_step_paths_t) :: paths
      real(dp), allocatable :: v0(:), init(:, :), zeros(:)
      real(dp) :: vartheta, rho, ratio
      logical :: conditional
      integer :: i, nsteps, np, m, floors
      conditional = .true.
      if (present(is_conditional_mc)) conditional = is_conditional_mc
      do i = 1, size(chain%ttms)
         if (any(chain%optiontypes_ttms(i)%v /= 'C' .and. chain%optiontypes_ttms(i)%v /= 'P')) &
            error stop 'rough inverse pricing requires a separately validated numeraire'
      end do
      if (size(timegrids) /= size(chain%ttms)) error stop 'chain inputs must have the same nonzero number of maturities'
      if (size(weights) /= size(nodes) .or. any(weights <= 0.0_dp)) error stop 'weights must be finite and positive'
      np = size(z0, 2)
      v0 = [(sigma0/sum(weights), i = 1, size(weights))]
      allocate (init(size(weights), np))
      do i = 1, np
         init(:, i) = v0
      end do
      vartheta = sqrt(beta**2 + orthog_vol**2)
      rho = 0.0_dp
      if (vartheta > 0.0_dp) rho = beta/vartheta
      ratio = 0.0_dp
      do i = 1, size(timegrids)
         ratio = max(ratio, sum(weights)*vartheta*sqrt(maxval(timegrids(i)%v(2:) - timegrids(i)%v(:size(timegrids(i)%v) - 1))))
      end do
      if (ratio > STEP_RULE_CONSTANT) write (*, '(a,f0.2,a)') 'warning: w_bar * vartheta * sqrt(h) = ', ratio, &
         ' exceeds the empirical split-step resolution bound 0.4'
      allocate (prices(size(chain%ttms)), stderrs(size(chain%ttms)))
      floors = 0
      do i = 1, size(chain%ttms)
         nsteps = size(timegrids(i)%v) - 1
         paths = simulate_split_step(nodes, weights, v0, theta, kappa1, kappa2, 0.0_dp, init, rho, vartheta, timegrids(i)%v, &
                                     z0(1:nsteps, :), z1(1:nsteps, :))
         floors = floors + paths%n_floor
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         if (conditional) then
            call compute_conditional_mc_payoff(rho*paths%jump - 0.5_dp*rho*rho*paths%qvar, (1.0_dp - rho*rho)*paths%qvar, &
                                               chain%forwards(i), chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                               prices(i)%v, stderrs(i)%v, chain%discfactors(i))
         else
            allocate (zeros(np))
            zeros = 0.0_dp
            call compute_conditional_mc_payoff(paths%log_spot, zeros, chain%forwards(i), chain%strikes_ttms(i)%v, &
                                               chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i))
            deallocate (zeros)
         end if
      end do
      if (floors > 0) write (*, '(a,i0,a)') 'warning: ', floors, ' path-steps were floored at 1e-6; prices are biased'
      if (present(n_floor)) n_floor = floors
      if (present(step_ratio)) step_ratio = ratio
   end subroutine rough_logsv_mc_chain_pricer_split_step

end module svm_split_simulation
