!> Experimental rough log-normal stochastic volatility (pricers/rough_logsv_pricer.py and
!> models/rough_logsv/{params,_classical_pde,_history,_history_fast,history,multilevel}.py):
!>
!> * parameters (sigma0, theta, kappa1, kappa2, beta, epsilon, H) and explicit exponential kernels;
!> * the H = 1/2 Fourier/backward PDE for the scalar volatility diffusion with the full quadratic
!>   drift (fitted exponential upwinding, Crank-Nicolson after two implicit half steps) and call
!>   prices by Gauss-Legendre quadrature on 0.5 - iu;
!> * the full-history split solver of the finite exponential lift with exact linear memory
!>   flows, the bounded half-tilted conditional payoffs, raw forwards and exact discrete moments;
!> * the multilevel estimator with a discrete classical control, independent replicates and
!>   pointwise t intervals, and the pricer dispatching between constant volatility, the PDE and
!>   the multilevel estimator.
!>
!> Python draws the coarse Brownian-bridge layer from scrambled Sobol nets (scipy.stats.qmc) and
!> the refinement normals from numpy's PCG64. This port draws both from independent svm_random
!> streams seeded from (entropy, phase, level, replicate, block, kind): the estimator, its
!> replicate structure and its intervals are unchanged, but sampled prices agree with Python
!> only within their confidence intervals. All deterministic parts agree to rounding.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_rough_logsv
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, ncdf_exact
   use svm_option_chain, only: option_chain_t
   use svm_random, only: rng_t
   use svm_basket, only: symmetric_eigen
   use svm_tdist, only: betainc
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp

   !> RoughLogSvParams
   type, public :: rough_logsv_params_t
      real(dp) :: sigma0 = 0.4_dp, theta = 0.4_dp, kappa1 = 2.0_dp, kappa2 = 2.0_dp, beta = 0.2_dp, epsilon = 1.0_dp
      real(dp) :: h = 0.3_dp
   contains
      procedure :: vartheta => rp_vartheta
      procedure :: rho => rp_rho
      procedure :: martingale_margin => rp_margin
   end type rough_logsv_params_t

   !> RoughKernel: nonnegative nodes (1/years), positive weights and the fractional target H
   type, public :: rough_kernel_t
      real(dp), allocatable :: nodes(:), weights(:)
      real(dp) :: h = 0.5_dp
      real(dp) :: smoothing = -1.0_dp   !< negative: none
   end type rough_kernel_t

   !> classical model sigma0, a, c, d, beta, epsilon of d sigma = (a + c sigma - d sigma^2) dt + ...
   type, public :: classical_model_t
      real(dp) :: sigma0 = 0.0_dp, a = 0.0_dp, c = 0.0_dp, d = 0.0_dp, beta = 0.0_dp, epsilon = 0.0_dp
   end type classical_model_t

   !> ClassicalPdeConfig
   type, public :: classical_pde_config_t
      integer :: subdivisions = 160
      real(dp) :: halfwidth = 6.0_dp
      integer :: steps_per_day = 8, degree = 384
      real(dp) :: cutoff = 256.0_dp
      logical :: gauge = .false.     !< formulation 'gauge' instead of 'direct'
   end type classical_pde_config_t

   !> prepared exact linear flows of the history solver
   type, public :: history_prep_t
      real(dp) :: s0 = 0.0_dp, nu = 0.0_dp, rho = 0.0_dp, k0 = 0.0_dp, d = 0.0_dp, dt = 0.0_dp, sigma_bar = 0.0_dp
      real(dp) :: tilt = 0.5_dp, ell = 0.0_dp
      real(dp), allocatable :: r(:), lam(:), qstar(:), decay(:), phi(:), reward(:, :)
   end type history_prep_t

   !> RoughMCConfig: nested grids and antithetic pairs per replicate
   type, public :: rough_mc_config_t
      integer, allocatable :: grids(:), pairs(:)
      integer :: replicates = 8, raw_pairs = 128, bridge_steps_per_day = 16, chunk_pairs = 32
      integer, allocatable :: entropy(:)
      integer :: phase = 1
   end type rough_mc_config_t

   !> DiscretePdeControl: validated discrete classical control means per quote (one-based expiry indices)
   type, public :: discrete_pde_control_t
      type(rough_logsv_params_t) :: params
      integer, allocatable :: days(:), expiry_indices(:)
      real(dp), allocatable :: strikes_over_forward(:), means(:), allowance(:), validation_errors(:, :)
      logical, allocatable :: is_call(:)
      integer :: steps_per_day = 16
   end type discrete_pde_control_t

   !> pricing summary in forward-normalized undiscounted units
   type, public :: rough_summary_t
      real(dp), allocatable :: price(:), standard_error(:), price_halfwidth(:), time_change(:), time_halfwidth(:)
      real(dp), allocatable :: smoothing_change(:), smoothing_halfwidth(:), raw_forward(:), raw_forward_halfwidth(:)
   end type rough_summary_t

   !> RoughPricingResult
   type, public :: rough_pricing_result_t
      type(vec_t), allocatable :: prices(:), standard_errors(:)
      logical :: has_standard_errors = .false.
      type(rough_summary_t) :: summary
      character(len=40) :: method = ''
      real(dp) :: minimum_sigma = 0.0_dp
      real(dp), allocatable :: level_replicates(:, :, :), smoothing_replicates(:, :), forward_replicates(:, :)
      logical :: calibration_ready = .false.
   end type rough_pricing_result_t

   !> RoughLogSVPricer
   type, public :: rough_logsv_pricer_t
      logical :: has_kernel = .false.
      type(rough_kernel_t) :: kernel, comparison_kernel
      type(rough_mc_config_t) :: mc_config
      logical :: has_control = .false.
      type(discrete_pde_control_t) :: control
      type(classical_pde_config_t) :: pde_config
   contains
      procedure :: price_chain_result => pr_price_chain_result
      procedure :: price_chain => pr_price_chain
   end type rough_logsv_pricer_t

   public :: validate_rough_params, new_rough_kernel, classical_kernel, classical_from_params, gauss_legendre
   public :: classical_transforms, classical_contour, classical_calls, classical_black, log_ndtr
   public :: prepare_history, simulate_history, conditional_payoffs, raw_forward, exact_linear_discrete_moments
   public :: brownian_bridge, aggregate_normal, summarize_replicates, student_t_ppf, default_rough_mc_config
   public :: validate_control, sample_multilevel, chain_coordinates

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   ! ---------------------------------------------------------------- parameters and kernels

   pure real(dp) function rp_vartheta(self)
      class(rough_logsv_params_t), intent(in) :: self
      rp_vartheta = hypot(self%beta, self%epsilon)
   end function rp_vartheta

   pure real(dp) function rp_rho(self)
      class(rough_logsv_params_t), intent(in) :: self
      rp_rho = 0.0_dp
      if (self%vartheta() > 0.0_dp) rp_rho = self%beta/self%vartheta()
   end function rp_rho

   pure real(dp) function rp_margin(self)
      class(rough_logsv_params_t), intent(in) :: self
      rp_margin = self%kappa2 - self%beta
   end function rp_margin

   subroutine validate_rough_params(p)
      type(rough_logsv_params_t), intent(in) :: p
      if (.not. all(is_finite([p%sigma0, p%theta, p%kappa1, p%kappa2, p%beta, p%epsilon, p%h]))) &
         error stop 'RoughLogSvParams must be finite'
      if (p%sigma0 <= 0.0_dp .or. min(p%theta, p%kappa1, p%kappa2, p%epsilon) < 0.0_dp) &
         error stop 'sigma0 must be positive; levels and speeds must be nonnegative'
      if (.not. (0.0_dp < p%h .and. p%h <= 0.5_dp)) error stop 'H must lie in (0, 0.5]'
   end subroutine validate_rough_params

   function new_rough_kernel(nodes, weights, h, smoothing) result(k)
      real(dp), intent(in) :: nodes(:), weights(:), h
      real(dp), intent(in), optional :: smoothing
      type(rough_kernel_t) :: k
      if (size(nodes) == 0 .or. size(weights) /= size(nodes) .or. .not. all(is_finite(nodes)) .or. &
          .not. all(is_finite(weights)) .or. any(nodes < 0.0_dp) .or. any(weights <= 0.0_dp) .or. &
          .not. (0.0_dp < h .and. h <= 0.5_dp)) error stop 'Kernel requires finite nonnegative nodes and positive weights'
      if (h == 0.5_dp) then
         if (size(nodes) /= 1 .or. nodes(1) /= 0.0_dp .or. weights(1) /= 1.0_dp) &
            error stop 'H=0.5 requires the exact constant kernel [0], [1]'
      end if
      k%nodes = nodes
      k%weights = weights
      k%h = h
      if (present(smoothing)) then
         if (.not. is_finite(smoothing) .or. smoothing <= 0.0_dp) error stop 'Kernel smoothing must be positive and finite'
         k%smoothing = smoothing
      end if
   end function new_rough_kernel

   type(rough_kernel_t) function classical_kernel() result(k)
      k = new_rough_kernel([0.0_dp], [1.0_dp], 0.5_dp)
   end function classical_kernel

   logical function same_kernel(a, b)
      type(rough_kernel_t), intent(in) :: a, b
      same_kernel = a%h == b%h .and. size(a%nodes) == size(b%nodes)
      if (same_kernel) same_kernel = all(a%nodes == b%nodes) .and. all(a%weights == b%weights) .and. &
                                     a%smoothing == b%smoothing
   end function same_kernel

   ! ---------------------------------------------------------------- classical PDE (H = 1/2)

   type(classical_model_t) function classical_from_params(p) result(m)
      type(rough_logsv_params_t), intent(in) :: p
      m = classical_model_t(p%sigma0, p%kappa1*p%theta, p%kappa2*p%theta - p%kappa1, p%kappa2, p%beta, p%epsilon)
   end function classical_from_params

   !> Gauss-Legendre nodes (ascending) and weights on [-1, 1] (scipy.special.roots_legendre)
   subroutine gauss_legendre(n, x, w)
      integer, intent(in) :: n
      real(dp), allocatable, intent(out) :: x(:), w(:)
      real(dp) :: z, p0, p1, p2, dp_, dz
      integer :: i, k, it
      allocate (x(n), w(n))
      do i = 1, n
         z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
         do it = 1, 100
            p0 = 1.0_dp; p1 = z
            do k = 2, n
               p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
               p0 = p1; p1 = p2
            end do
            if (n == 1) then
               p1 = z; p0 = 1.0_dp
            end if
            dp_ = n*(z*p1 - p0)/(z*z - 1.0_dp)
            dz = p1/dp_
            z = z - dz
            if (abs(dz) <= 2.0_dp*epsilon(1.0_dp)) exit
         end do
         p0 = 1.0_dp; p1 = z
         do k = 2, n
            p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k
            p0 = p1; p1 = p2
         end do
         dp_ = n*(z*p1 - p0)/(z*z - 1.0_dp)
         x(n + 1 - i) = z
         w(n + 1 - i) = 2.0_dp/((1.0_dp - z*z)*dp_*dp_)
      end do
   end subroutine gauss_legendre

   !> Gauss-Legendre contour nodes u and weights on [0, cutoff]
   subroutine classical_contour(degree, cutoff, u, w)
      integer, intent(in) :: degree
      real(dp), intent(in) :: cutoff
      real(dp), allocatable, intent(out) :: u(:), w(:)
      call gauss_legendre(degree, u, w)
      u = (u + 1.0_dp)*cutoff/2.0_dp
      w = w*cutoff/2.0_dp
   end subroutine classical_contour

   !> exponentially fitted drift rates (Scharfetter-Gummel)
   subroutine fitted_rates(drift, diffusion, dy, lower, upper)
      real(dp), intent(in) :: drift(:), diffusion, dy
      real(dp), intent(out) :: lower(:), upper(:)
      integer :: i
      if (diffusion == 0.0_dp) then
         lower = max(-drift, 0.0_dp)/dy
         upper = max(drift, 0.0_dp)/dy
         return
      end if
      do i = 1, size(drift)
         lower(i) = diffusion/dy**2*bernoulli(drift(i)*dy/diffusion)
         upper(i) = diffusion/dy**2*bernoulli(-drift(i)*dy/diffusion)
      end do
   contains
      pure real(dp) function bernoulli(x)
         real(dp), intent(in) :: x
         if (abs(x) < 1e-5_dp) then
            bernoulli = 1.0_dp - x/2.0_dp + x**2/12.0_dp - x**4/720.0_dp
         else if (x >= 700.0_dp) then
            bernoulli = 0.0_dp
         else if (x <= -700.0_dp) then
            bernoulli = -x
         else
            bernoulli = x/expm1_(x)
         end if
      end function bernoulli
   end subroutine fitted_rates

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

   !> transforms E[exp(-z X_T ...)] at the days for each z (transforms of _classical_pde.py)
   function classical_transforms(model, z, days, subdivisions, halfwidth, per_day, gauge, psi, killed) result(out)
      type(classical_model_t), intent(in) :: model
      complex(dp), intent(in) :: z(:)
      integer, intent(in) :: days(:)
      integer, intent(in), optional :: subdivisions, per_day
      real(dp), intent(in), optional :: halfwidth
      logical, intent(in), optional :: gauge, killed
      complex(dp), intent(in), optional :: psi
      complex(dp) :: out(size(days), size(z))
      integer :: sub, pd, n, center, i, j, m
      real(dp) :: hw, h, nu2
      real(dp), allocatable :: y(:), sigma(:), v(:), drift(:), lo_r(:), up_r(:), b(:)
      complex(dp), allocatable :: lower(:), upper(:), diag(:), potential(:), initial(:)
      complex(dp) :: q, ps, loading, factors(3)
      logical :: gg, kk
      sub = 160; pd = 8; hw = 6.0_dp; gg = .false.; kk = .false.; ps = (0.0_dp, 0.0_dp)
      if (present(subdivisions)) sub = subdivisions
      if (present(per_day)) pd = per_day
      if (present(halfwidth)) hw = halfwidth
      if (present(gauge)) gg = gauge
      if (present(killed)) kk = killed
      if (present(psi)) ps = psi
      if (any(days(2:) - days(:size(days) - 1) <= 0) .or. days(1) <= 0) error stop 'days must be positive and increasing'
      n = nint(2.0_dp*hw*sub)
      if (mod(n, 2) /= 0) error stop 'PDE grid must have an even number of intervals'
      y = [(log(model%sigma0) + real(i, dp)/sub, i = -n/2, n/2)]
      sigma = exp(y)
      center = n/2       ! interior index (1-based) of sigma0
      h = 1.0_dp/sub
      nu2 = model%beta**2 + model%epsilon**2
      v = sigma(2:size(sigma) - 1)
      m = size(v)
      drift = model%a/v + model%c - model%d*v - 0.5_dp*nu2
      allocate (lo_r(m), up_r(m), lower(m), upper(m), diag(m), potential(m), initial(m))
      do j = 1, size(z)
         q = 0.5_dp*z(j)*(z(j) - 1.0_dp) - ps
         if (.not. gg) then
            call fitted_rates(drift + real(z(j), dp)*model%beta*v, 0.5_dp*nu2, h, lo_r, up_r)
            lower = cmplx(lo_r, 0.0_dp, dp) - cmplx(0.0_dp, 1.0_dp, dp)*aimag(z(j))*model%beta*v/(2.0_dp*h)
            upper = cmplx(up_r, 0.0_dp, dp) + cmplx(0.0_dp, 1.0_dp, dp)*aimag(z(j))*model%beta*v/(2.0_dp*h)
            potential = q*v*v
            initial = (1.0_dp, 0.0_dp)
            factors = (1.0_dp, 0.0_dp)
         else
            if (nu2 <= 0.0_dp) error stop 'the gauge formulation requires nonzero vol-of-vol'
            call fitted_rates(drift, 0.5_dp*nu2, h, lo_r, up_r)
            lower = lo_r
            upper = up_r
            loading = z(j)*model%beta/nu2
            b = model%a + model%c*v - model%d*v*v
            potential = (0.5_dp*(z(j)*z(j)*(1.0_dp - model%beta**2/nu2) - z(j)) - ps)*v*v - loading*b
            initial = exp(loading*v)
            factors = exp(loading*[sigma(1), sigma(size(sigma)), model%sigma0])
         end if
         diag = -(lower + upper) + potential
         out(:, j) = evolve(lower, diag, upper, initial, factors, q, [sigma(1), sigma(size(sigma))], center, days, pd, kk)
      end do
      if (.not. all(is_finite(real(out, dp))) .or. .not. all(is_finite(aimag(out)))) error stop 'Nonfinite transform'
   end function classical_transforms

   subroutine factorize(lower, diag, upper, dt, theta, inv, cp)
      complex(dp), intent(in) :: lower(:), diag(:), upper(:)
      real(dp), intent(in) :: dt, theta
      complex(dp), intent(out) :: inv(:), cp(:)
      integer :: j
      inv(1) = 1.0_dp/(1.0_dp - theta*dt*diag(1))
      cp(1) = -theta*dt*upper(1)*inv(1)
      do j = 2, size(diag)
         inv(j) = 1.0_dp/(1.0_dp - theta*dt*diag(j) + theta*dt*lower(j)*cp(j - 1))
         cp(j) = -theta*dt*upper(j)*inv(j)
      end do
   end subroutine factorize

   function advance(values, lower, diag, upper, inv, cp, dt, theta, old_b, new_b) result(rhs)
      complex(dp), intent(in) :: values(:), lower(:), diag(:), upper(:), inv(:), cp(:), old_b(2), new_b(2)
      real(dp), intent(in) :: dt, theta
      complex(dp) :: rhs(size(values))
      integer :: n, j
      n = size(values)
      do j = 1, n
         rhs(j) = (1.0_dp + (1.0_dp - theta)*dt*diag(j))*values(j)
         if (j > 1) rhs(j) = rhs(j) + (1.0_dp - theta)*dt*lower(j)*values(j - 1)
         if (j < n) rhs(j) = rhs(j) + (1.0_dp - theta)*dt*upper(j)*values(j + 1)
      end do
      rhs(1) = rhs(1) + dt*lower(1)*((1.0_dp - theta)*old_b(1) + theta*new_b(1))
      rhs(n) = rhs(n) + dt*upper(n)*((1.0_dp - theta)*old_b(2) + theta*new_b(2))
      rhs(1) = rhs(1)*inv(1)
      do j = 2, n
         rhs(j) = (rhs(j) + theta*dt*lower(j)*rhs(j - 1))*inv(j)
      end do
      do j = n - 1, 1, -1
         rhs(j) = rhs(j) - cp(j)*rhs(j + 1)
      end do
   end function advance

   function evolve(lower, diag, upper, initial, factors, q, edge_sigma, center, days, per_day, killed) result(outputs)
      complex(dp), intent(in) :: lower(:), diag(:), upper(:), initial(:), factors(3), q
      real(dp), intent(in) :: edge_sigma(2)
      integer, intent(in) :: center, days(:), per_day
      logical, intent(in) :: killed
      complex(dp) :: outputs(size(days))
      complex(dp) :: value(size(diag)), inv(size(diag)), cp(size(diag)), inv_be(size(diag)), cp_be(size(diag))
      complex(dp) :: old(2), new(2)
      real(dp) :: dt
      integer :: step, target, half, j
      dt = 1.0_dp/(365.0_dp*per_day)
      value = initial
      call factorize(lower, diag, upper, dt, 0.5_dp, inv, cp)
      call factorize(lower, diag, upper, dt/2.0_dp, 1.0_dp, inv_be, cp_be)
      target = 1
      do step = 0, days(size(days))*per_day - 1
         if (step == 0) then
            do half = 0, 1
               old = (0.0_dp, 0.0_dp); new = (0.0_dp, 0.0_dp)
               if (.not. killed) then
                  do j = 1, 2
                     old(j) = factors(j)*exp(q*edge_sigma(j)**2*half*dt/2.0_dp)
                     new(j) = factors(j)*exp(q*edge_sigma(j)**2*(half + 1)*dt/2.0_dp)
                  end do
               end if
               value = advance(value, lower, diag, upper, inv_be, cp_be, dt/2.0_dp, 1.0_dp, old, new)
            end do
         else
            old = (0.0_dp, 0.0_dp); new = (0.0_dp, 0.0_dp)
            if (.not. killed) then
               do j = 1, 2
                  old(j) = factors(j)*exp(q*edge_sigma(j)**2*step*dt)
                  new(j) = factors(j)*exp(q*edge_sigma(j)**2*(step + 1)*dt)
               end do
            end if
            value = advance(value, lower, diag, upper, inv, cp, dt, 0.5_dp, old, new)
         end if
         if (step + 1 == days(target)*per_day) then
            outputs(target) = value(center)/factors(3)
            target = target + 1
         end if
      end do
   end function evolve

   !> undiscounted forward-normalized call prices 1 - sqrt(k)/pi int Re(...)/(u^2 + 1/4)
   function classical_calls(u, weights, m, k) result(c)
      real(dp), intent(in) :: u(:), weights(:), k(:)
      complex(dp), intent(in) :: m(:)
      real(dp) :: c(size(k))
      integer :: i
      do i = 1, size(k)
         c(i) = 1.0_dp - sqrt(k(i))/pi*sum(real(exp(cmplx(0.0_dp, 1.0_dp, dp)*log(k(i))*u)*m, dp)/(u*u + 0.25_dp)*weights)
      end do
   end function classical_calls

   elemental real(dp) function classical_black(k, variance, forward) result(c)
      real(dp), intent(in) :: k, variance, forward
      real(dp) :: root, d1
      root = sqrt(variance)
      d1 = (log(forward/k) + variance/2.0_dp)/root
      c = forward*ncdf_exact(d1) - k*ncdf_exact(d1 - root)
   end function classical_black

   ! ---------------------------------------------------------------- history solver

   !> log of the standard normal CDF (scipy.special.log_ndtr)
   elemental real(dp) function log_ndtr(x)
      real(dp), intent(in) :: x
      real(dp), parameter :: rt2 = 1.41421356237309504880_dp
      if (x > 6.0_dp) then
         log_ndtr = log1p_(-0.5_dp*erfc(x/rt2))
      else if (x > -5.0_dp) then
         log_ndtr = log(0.5_dp*erfc(-x/rt2))
      else
         log_ndtr = log(0.5_dp) + log(erfc_scaled(-x/rt2)) - x*x/2.0_dp
      end if
   end function log_ndtr

   pure real(dp) function log1p_(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = 1.0_dp + x
      if (u == 1.0_dp) then
         log1p_ = x
      else
         log1p_ = log(u)*x/(u - 1.0_dp)
      end if
   end function log1p_

   elemental real(dp) function logaddexp(a, b)
      real(dp), intent(in) :: a, b
      logaddexp = max(a, b) + log1p_(exp(-abs(a - b)))
   end function logaddexp

   !> exact linear memory flows for a fixed step and sampling tilt (prepare_history)
   function prepare_history(params, kernel, dt, tilt) result(p)
      type(rough_logsv_params_t), intent(in) :: params
      type(rough_kernel_t), intent(in) :: kernel
      real(dp), intent(in) :: dt
      real(dp), intent(in), optional :: tilt
      type(history_prep_t) :: p
      real(dp), allocatable :: root(:), matrix(:, :), qq(:, :), rates(:), gram(:, :), affine(:, :)
      real(dp) :: a, c, d, nu, hh, pr
      integer :: n, i, j
      call validate_rough_params(params)
      p%tilt = 0.5_dp
      if (present(tilt)) p%tilt = tilt
      if (params%h /= kernel%h) error stop 'Parameter H and kernel target H differ'
      if (.not. is_finite(dt) .or. dt <= 0.0_dp .or. (p%tilt /= 0.0_dp .and. p%tilt /= 0.5_dp)) &
         error stop 'Positive dt and tilt zero or one half are required'
      nu = params%vartheta()
      if (nu == 0.0_dp) error stop 'History splitting requires nonzero noise; use constant-volatility pricing'
      a = params%kappa1*params%theta
      c = params%kappa2*params%theta - params%kappa1
      d = params%kappa2
      n = size(kernel%nodes)
      root = sqrt(kernel%weights)
      p%k0 = sum(kernel%weights)
      p%ell = c - 0.5_dp*p%k0*nu**2
      allocate (matrix(n, n))
      do j = 1, n
         matrix(:, j) = -p%ell*root*root(j)
         matrix(j, j) = matrix(j, j) + kernel%nodes(j)
      end do
      call symmetric_eigen(matrix, p%lam, qq)
      p%r = matmul(transpose(qq), root)
      if (minval(p%lam) <= 0.0_dp .or. abs(dot_product(p%r, p%r)/p%k0 - 1.0_dp) >= 1e-12_dp) &
         error stop 'Kernel/model outside the positive-spectrum solver domain'
      p%qstar = (a + p%ell*params%sigma0)*p%r/p%lam
      p%sigma_bar = params%sigma0 + dot_product(p%r, p%qstar)
      hh = dt/2.0_dp
      p%decay = exp(-p%lam*hh)
      p%phi = -[(expm1_(-p%lam(i)*hh), i = 1, n)]/p%lam
      rates = [0.0_dp, p%lam]
      allocate (gram(n + 1, n + 1))
      do i = 1, n + 1
         do j = 1, n + 1
            pr = rates(i) + rates(j)
            if (pr > 0.0_dp) then
               gram(i, j) = -expm1_(-pr*hh)/pr
            else
               gram(i, j) = hh
            end if
         end do
      end do
      allocate (affine(n + 1, n + 1))
      affine = 0.0_dp
      affine(1, 1) = p%sigma_bar
      affine(2:, 1) = -p%r*p%qstar
      do i = 1, n
         affine(i + 1, i + 1) = p%r(i)
      end do
      p%reward = matmul(transpose(affine), matmul(gram, affine))
      p%s0 = params%sigma0
      p%nu = nu
      p%rho = params%beta/nu
      p%d = d
      p%dt = dt
   end function prepare_history

   !> I, J, volatility and reserved zeros at the observation steps: out(4, stops, paths);
   !> normal(steps, paths) holds the Gaussian increments (fused split of _history_fast)
   subroutine simulate_history(p, normal, stops, out, minimum)
      type(history_prep_t), intent(in) :: p
      real(dp), intent(in) :: normal(:, :)
      integer, intent(in) :: stops(:)
      real(dp), allocatable, intent(out) :: out(:, :, :)
      real(dp), intent(out) :: minimum
      real(dp) :: v(size(p%r)), aa(size(p%r)), bb(size(p%r)), dd(size(p%r))
      real(dp) :: sqdt, co, logco, held, first, ii, jj, z, shifted, before, ln, lp, after, delta
      integer :: n, np, path, step, target, f
      n = size(normal, 1)
      np = size(normal, 2)
      if (size(stops) == 0 .or. stops(1) < 1 .or. any(stops(2:) - stops(:size(stops) - 1) <= 0) .or. &
          stops(size(stops)) /= n .or. .not. all(is_finite(normal))) &
         error stop 'Finite Gaussian tape and increasing integer stops ending at its length required'
      allocate (out(4, size(stops), np))
      out = 0.0_dp
      minimum = huge(1.0_dp)
      sqdt = sqrt(p%dt)
      aa = p%decay*p%decay
      bb = p%decay*p%r/p%k0
      dd = p%decay*p%r
      co = p%k0*p%d*p%dt/2.0_dp
      logco = 0.0_dp
      if (co > 0.0_dp) logco = log(co)
      do path = 1, np
         v = -p%qstar
         held = p%s0
         first = p%sigma_bar + dot_product(dd, v)
         ii = 0.0_dp
         jj = 0.0_dp
         target = 1
         do step = 1, n
            if (held <= 0.0_dp .or. first <= 0.0_dp .or. .not. is_finite(held + first)) &
               error stop 'Nonpositive or nonfinite held/half-flow state'
            z = normal(step, path)
            ii = ii + held*held*p%dt
            jj = jj + held*sqdt*z
            shifted = z + p%tilt*p%rho*held*sqdt
            before = first/(1.0_dp + co*first)
            ln = log(before) + p%k0*p%nu*sqdt*shifted
            if (co > 0.0_dp) then
               lp = logco + ln
               if (lp > 0.0_dp) then
                  after = exp(-logco - log1p_(exp(-lp)))
               else
                  after = exp(ln - log1p_(exp(lp)))
               end if
            else
               after = exp(ln)
            end if
            delta = after - first
            held = p%sigma_bar
            first = p%sigma_bar
            do f = 1, size(p%r)
               v(f) = aa(f)*v(f) + bb(f)*delta
               held = held + p%r(f)*v(f)
               first = first + dd(f)*v(f)
            end do
            minimum = min(minimum, held, after)
            if (held <= 0.0_dp .or. .not. is_finite(held + ii + jj)) error stop 'Invalid output; no floors, resets or deletions'
            if (step == stops(target)) then
               out(1, target, path) = ii
               out(2, target, path) = jj
               out(3, target, path) = held
               target = target + 1
            end if
         end do
      end do
   end subroutine simulate_history

   !> bounded half-tilted conditional payoffs in units of the forward (complement formula)
   elemental real(dp) function conditional_payoffs(integral, jump, rho, k, is_call) result(pay)
      real(dp), intent(in) :: integral, jump, rho, k
      logical, intent(in) :: is_call
      real(dp) :: v, z, lc, root, first, second, complement
      v = (1.0_dp - rho*rho)*integral
      z = rho*jump - log(k)
      lc = -integral/8.0_dp - abs(z)/2.0_dp
      if (v > 0.0_dp) then
         root = sqrt(v)
         first = -z/2.0_dp + v/8.0_dp + log_ndtr((z - v/2.0_dp)/root)
         second = z/2.0_dp + v/8.0_dp + log_ndtr((-z - v/2.0_dp)/root)
         lc = -integral/8.0_dp + logaddexp(first, second)
      end if
      complement = sqrt(k)*exp(lc)
      if (is_call) then
         pay = 1.0_dp - complement
      else
         pay = k - complement
      end if
   end function conditional_payoffs

   !> ordinary-measure conditional forward exp(rho J - rho^2 I / 2)
   elemental real(dp) function raw_forward(integral, jump, rho)
      real(dp), intent(in) :: integral, jump, rho
      raw_forward = exp(rho*jump - 0.5_dp*rho*rho*integral)
   end function raw_forward

   !> exact discrete first and second moments and adapted integrated variance (3, stops),
   !> linear drift and ordinary measure only
   function exact_linear_discrete_moments(p, stops) result(res)
      type(history_prep_t), intent(in) :: p
      integer, intent(in) :: stops(:)
      real(dp), allocatable :: res(:, :)
      real(dp), allocatable :: cm(:, :), dv(:), f(:), s(:), v(:), cs(:)
      real(dp) :: m1, m2, scalar, integ
      integer :: n, i, j, step, target
      if (p%tilt /= 0.0_dp .or. p%d /= 0.0_dp) error stop 'Exact discrete moments require linear drift and ordinary measure'
      n = size(p%r) + 1
      allocate (cm(n, n), dv(n), f(n), s(n), v(n))
      cm = 0.0_dp
      cm(1, 1) = 1.0_dp
      dv(1) = 1.0_dp; f(1) = 0.0_dp; s(1) = p%s0; v(1) = 0.0_dp
      do i = 2, n
         dv(i) = p%decay(i - 1)
         f(i) = (1.0_dp - p%decay(i - 1))*p%qstar(i - 1)
         s(i) = p%r(i - 1)
         v(i) = p%r(i - 1)/p%k0
      end do
      m1 = expm1_(0.5_dp*(p%k0*p%nu)**2*p%dt)
      m2 = expm1_(2.0_dp*(p%k0*p%nu)**2*p%dt) - 2.0_dp*m1
      allocate (res(3, size(stops)))
      integ = 0.0_dp
      target = 1
      do step = 1, stops(size(stops))
         integ = integ + p%dt*dot_product(s, matmul(cm, s))
         cm = cov_a(cm)
         cs = matmul(cm, s)
         scalar = dot_product(s, cs)
         do i = 1, n
            do j = 1, n
               cm(i, j) = cm(i, j) + m1*(v(i)*cs(j) + cs(i)*v(j)) + m2*scalar*v(i)*v(j)
            end do
         end do
         cm = cov_a(cm)
         if (step == stops(target)) then
            res(1, target) = dot_product(s, cm(1, :))
            res(2, target) = dot_product(s, matmul(cm, s))
            res(3, target) = integ
            target = target + 1
         end if
      end do
   contains
      function cov_a(c) result(o)
         real(dp), intent(in) :: c(:, :)
         real(dp) :: o(size(c, 1), size(c, 2))
         integer :: a, b
         do a = 1, size(c, 1)
            do b = 1, size(c, 2)
               o(a, b) = dv(a)*dv(b)*c(a, b) + dv(a)*c(a, 1)*f(b) + f(a)*c(1, b)*dv(b) + f(a)*f(b)
            end do
         end do
      end function cov_a
   end function exact_linear_discrete_moments

   ! ---------------------------------------------------------------- multilevel

   !> map independent normals z(paths, n) to breadth-first Brownian-bridge increments (n, paths)
   function brownian_bridge(z) result(dw)
      real(dp), intent(in) :: z(:, :)
      real(dp) :: dw(size(z, 2), size(z, 1))
      real(dp) :: w(0:size(z, 2), size(z, 1))
      integer :: left(size(z, 2)), right(size(z, 2))
      integer :: n, rd, wr, col, lo, hi, mid
      n = size(z, 2)
      w = 0.0_dp
      w(n, :) = sqrt(real(n, dp))*z(:, 1)
      left(1) = 0; right(1) = n
      rd = 1; wr = 2; col = 2
      do while (rd < wr)
         lo = left(rd); hi = right(rd)
         rd = rd + 1
         if (hi - lo <= 1) cycle
         mid = (lo + hi)/2
         w(mid, :) = ((hi - mid)*w(lo, :) + (mid - lo)*w(hi, :))/real(hi - lo, dp) + &
                     sqrt(real((mid - lo)*(hi - mid), dp)/real(hi - lo, dp))*z(:, col)
         col = col + 1
         if (mid - lo > 1) then
            left(wr) = lo; right(wr) = mid; wr = wr + 1
         end if
         if (hi - mid > 1) then
            left(wr) = mid; right(wr) = hi; wr = wr + 1
         end if
      end do
      dw = w(1:n, :) - w(0:n - 1, :)
   end function brownian_bridge

   !> sum nested Brownian increments z(steps, paths) onto a coarser grid
   function aggregate_normal(z, grid, coarser) result(zc)
      real(dp), intent(in) :: z(:, :)
      integer, intent(in) :: grid, coarser
      real(dp), allocatable :: zc(:, :)
      integer :: block, i, b
      if (mod(grid, coarser) /= 0) error stop 'Nested Brownian grids required'
      block = grid/coarser
      if (block == 1) then
         zc = z
         return
      end if
      allocate (zc(size(z, 1)/block, size(z, 2)))
      zc = 0.0_dp
      do i = 1, size(zc, 1)
         do b = 1, block
            zc(i, :) = zc(i, :) + z((i - 1)*block + b, :)
         end do
      end do
      zc = zc/sqrt(real(block, dp))
   end function aggregate_normal

   !> Student t quantile by bisection of the CDF from the regularized incomplete beta
   real(dp) function student_t_ppf(q, df) result(t)
      real(dp), intent(in) :: q
      integer, intent(in) :: df
      real(dp) :: lo, hi, mid, cdf
      integer :: it
      lo = -1e3_dp; hi = 1e3_dp
      do it = 1, 300
         mid = 0.5_dp*(lo + hi)
         cdf = 0.5_dp*betainc(0.5_dp*df, 0.5_dp, df/(df + mid*mid))
         if (mid > 0.0_dp) cdf = 1.0_dp - cdf
         if (cdf < q) then
            lo = mid
         else
            hi = mid
         end if
         if (hi - lo <= 4.0_dp*epsilon(1.0_dp)*max(1.0_dp, abs(mid))) exit
      end do
      t = 0.5_dp*(lo + hi)
   end function student_t_ppf

   !> means and pointwise t intervals from independent replicates; levels(level, replicate,
   !> quote), smoothing(replicate, quote), forwards(replicate, expiry), allowance per quote
   function summarize_replicates(levels, smoothing, forwards, allowance) result(s)
      real(dp), intent(in) :: levels(:, :, :), smoothing(:, :), forwards(:, :), allowance(:)
      type(rough_summary_t) :: s
      real(dp) :: quantile
      integer :: reps, nl, nq, l, q
      nl = size(levels, 1); reps = size(levels, 2); nq = size(levels, 3)
      if (nl < 2 .or. reps < 2 .or. size(smoothing, 1) /= reps .or. size(smoothing, 2) /= nq .or. &
          size(forwards, 1) /= reps) error stop 'Complete finite level, smoothing and raw-forward replicates required'
      if (any(allowance < 0.0_dp)) error stop 'Nonnegative finite control allowance required'
      quantile = student_t_ppf(0.975_dp, reps - 1)
      allocate (s%price(nq), s%standard_error(nq))
      s%price = 0.0_dp
      s%standard_error = 0.0_dp
      do l = 1, nl
         do q = 1, nq
            s%price(q) = s%price(q) + sum(levels(l, :, q))/reps
            s%standard_error(q) = s%standard_error(q) + var1(levels(l, :, q))/reps
         end do
      end do
      s%standard_error = sqrt(s%standard_error)
      s%price_halfwidth = quantile*s%standard_error + allowance
      allocate (s%time_change(nq), s%time_halfwidth(nq), s%smoothing_change(nq), s%smoothing_halfwidth(nq))
      do q = 1, nq
         s%time_change(q) = sum(levels(nl, :, q))/reps
         s%time_halfwidth(q) = quantile*sqrt(var1(levels(nl, :, q)))/sqrt(real(reps, dp))
         s%smoothing_change(q) = sum(smoothing(:, q))/reps
         s%smoothing_halfwidth(q) = quantile*sqrt(var1(smoothing(:, q)))/sqrt(real(reps, dp))
      end do
      allocate (s%raw_forward(size(forwards, 2)), s%raw_forward_halfwidth(size(forwards, 2)))
      do q = 1, size(forwards, 2)
         s%raw_forward(q) = sum(forwards(:, q))/reps
         s%raw_forward_halfwidth(q) = quantile*sqrt(var1(forwards(:, q)))/sqrt(real(reps, dp))
      end do
   contains
      pure real(dp) function var1(x)
         real(dp), intent(in) :: x(:)
         var1 = sum((x - sum(x)/size(x))**2)/(size(x) - 1)
      end function var1
   end function summarize_replicates

   !> the default RoughMCConfig allocation
   type(rough_mc_config_t) function default_rough_mc_config() result(c)
      c%grids = [32, 64]
      c%pairs = [128, 64]
      c%entropy = [20261118, 3101]
   end function default_rough_mc_config

   subroutine validate_config(c)
      type(rough_mc_config_t), intent(in) :: c
      integer :: i
      if (c%replicates < 2 .or. size(c%grids) < 2 .or. size(c%grids) /= size(c%pairs)) &
         error stop 'At least two levels and two independent scrambles required'
      if (mod(c%grids(1), c%bridge_steps_per_day) /= 0) error stop 'Nested grids must double and include the bridge grid'
      do i = 2, size(c%grids)
         if (c%grids(i) /= 2*c%grids(i - 1)) error stop 'Nested grids must double and include the bridge grid'
      end do
      if (any(iand(c%pairs, c%pairs - 1) /= 0) .or. iand(c%raw_pairs, c%raw_pairs - 1) /= 0 .or. &
          iand(c%chunk_pairs, c%chunk_pairs - 1) /= 0) error stop 'pair and chunk counts must be powers of two'
   end subroutine validate_config

   !> check that the control mean belongs to these quote coordinates and time step
   subroutine validate_control(control, days, expiry_indices, strikes, calls, config)
      type(discrete_pde_control_t), intent(in) :: control
      integer, intent(in) :: days(:), expiry_indices(:)
      real(dp), intent(in) :: strikes(:)
      logical, intent(in) :: calls(:)
      type(rough_mc_config_t), intent(in) :: config
      integer :: n
      call validate_rough_params(control%params)
      n = size(control%means)
      if (control%params%h /= 0.5_dp .or. control%params%martingale_margin() < 0.0_dp .or. n == 0 .or. &
          size(control%allowance) /= n .or. size(control%validation_errors, 1) /= n .or. &
          size(control%validation_errors, 2) < 2 .or. any(control%allowance < 0.0_dp)) &
         error stop 'Independently validated discrete control mean required'
      if (any(abs(control%validation_errors) > spread(control%allowance, 2, size(control%validation_errors, 2)))) &
         error stop 'Independently validated discrete control mean required'
      if (size(control%days) /= size(days) .or. size(control%expiry_indices) /= size(expiry_indices) .or. &
          size(control%strikes_over_forward) /= size(strikes) .or. size(control%is_call) /= size(calls)) &
         error stop 'Control mean belongs to different quote coordinates'
      if (any(control%days /= days) .or. any(control%expiry_indices /= expiry_indices) .or. &
          any(control%strikes_over_forward /= strikes) .or. any(control%is_call .neqv. calls)) &
         error stop 'Control mean belongs to different quote coordinates'
      if (config%bridge_steps_per_day /= control%steps_per_day) error stop 'Control mean was validated at a different time step'
   end subroutine validate_control

   !> stream seed for one (phase, level, replicate, block, kind)
   integer function stream_seed(config, level, replicate, block, kind) result(s)
      type(rough_mc_config_t), intent(in) :: config
      integer, intent(in) :: level, replicate, block, kind
      integer(kind=8) :: h
      integer :: i
      h = 1469598103_8
      do i = 1, size(config%entropy)
         h = modulo(h*1000003_8 + int(config%entropy(i), 8), 2147483647_8)
      end do
      h = modulo(h*1000003_8 + int(config%phase, 8)*97_8 + int(level, 8)*7919_8 + int(replicate, 8)*104729_8 + &
                 int(block, 8)*1299709_8 + int(kind, 8)*15485863_8, 2147483647_8)
      s = int(h)
   end function stream_seed

   !> standard normal quantile (Acklam's rational approximation polished by Newton)
   elemental real(dp) function ndtri(p) result(x)
      real(dp), intent(in) :: p
      real(dp), parameter :: a(6) = [-3.969683028665376e+01_dp, 2.209460984245205e+02_dp, -2.759285104469687e+02_dp, &
                                     1.383577518672690e+02_dp, -3.066479806614716e+01_dp, 2.506628277459239e+00_dp]
      real(dp), parameter :: b(5) = [-5.447609879822406e+01_dp, 1.615858368580409e+02_dp, -1.556989798598866e+02_dp, &
                                     6.680131188771972e+01_dp, -1.328068155288572e+01_dp]
      real(dp), parameter :: c(6) = [-7.784894002430293e-03_dp, -3.223964580411365e-01_dp, -2.400758277161838e+00_dp, &
                                     -2.549732539343734e+00_dp, 4.374664141464968e+00_dp, 2.938163982698783e+00_dp]
      real(dp), parameter :: d(4) = [7.784695709041462e-03_dp, 3.224671290700398e-01_dp, 2.445134137142996e+00_dp, &
                                     3.754408661907416e+00_dp]
      real(dp) :: q, r, e
      integer :: it
      if (p < 0.02425_dp) then
         q = sqrt(-2.0_dp*log(p))
         x = (((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
      else if (p > 1.0_dp - 0.02425_dp) then
         q = sqrt(-2.0_dp*log(1.0_dp - p))
         x = -(((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
      else
         q = p - 0.5_dp
         r = q*q
         x = (((((a(1)*r + a(2))*r + a(3))*r + a(4))*r + a(5))*r + a(6))*q/ &
             (((((b(1)*r + b(2))*r + b(3))*r + b(4))*r + b(5))*r + 1.0_dp)
      end if
      do it = 1, 2
         e = 0.5_dp*erfc(-x/sqrt(2.0_dp)) - p
         x = x - e*sqrt(2.0_dp*pi)*exp(0.5_dp*x*x)
      end do
   end function ndtri

   !> bridge/refinement tape of one batch: (days*grid, 2*pairs) with antithetic partners
   function normal_block(config, days_last, level, replicate, block, grid, pairs) result(zz)
      type(rough_mc_config_t), intent(in) :: config
      integer, intent(in) :: days_last, level, replicate, block, grid, pairs
      real(dp), allocatable :: zz(:, :)
      type(rng_t) :: net, rng
      real(dp), allocatable :: u(:, :), coarse(:, :), z(:, :)
      integer :: dim, cell, nb, a, p, k
      dim = days_last*config%bridge_steps_per_day
      call net%seed(stream_seed(config, level, replicate, block, 0))
      allocate (u(pairs, dim))
      do p = 1, pairs
         do k = 1, dim
            u(p, k) = net%uniform()
            do while (u(p, k) <= 0.0_dp)
               u(p, k) = net%uniform()
            end do
         end do
      end do
      coarse = brownian_bridge(ndtri(u))
      call rng%seed(stream_seed(config, level, replicate, block, 1))
      allocate (z(days_last*grid, pairs))
      do p = 1, pairs
         do k = 1, days_last*grid
            z(k, p) = rng%normal()
         end do
      end do
      cell = grid/config%bridge_steps_per_day
      nb = dim
      do a = 1, nb
         do p = 1, pairs
            z((a - 1)*cell + 1:a*cell, p) = z((a - 1)*cell + 1:a*cell, p) - sum(z((a - 1)*cell + 1:a*cell, p))/cell + &
                                            coarse(a, p)/sqrt(real(cell, dp))
         end do
      end do
      allocate (zz(size(z, 1), 2*pairs))
      zz(:, 1:pairs) = z
      zz(:, pairs + 1:) = -z
   end function normal_block

   !> quote prices (quotes, paths) from full path statistics out(4, expiries, paths)
   function prices_from_states(states, rho, expiry_indices, strikes, calls) result(pr)
      real(dp), intent(in) :: states(:, :, :), rho, strikes(:)
      integer, intent(in) :: expiry_indices(:)
      logical, intent(in) :: calls(:)
      real(dp) :: pr(size(strikes), size(states, 3))
      integer :: q
      do q = 1, size(strikes)
         pr(q, :) = conditional_payoffs(states(1, expiry_indices(q), :), states(2, expiry_indices(q), :), rho, strikes(q), &
                                        calls(q))
      end do
   end function prices_from_states

   !> bounded serial multilevel experiment with a separate raw-forward sample (sample_multilevel);
   !> expiry_indices are one-based
   subroutine sample_multilevel(params, kernel, comparison_kernel, config, control, days, expiry_indices, strikes, calls, &
                                summary, level_reps, smooth, forwards, minimum)
      type(rough_logsv_params_t), intent(in) :: params
      type(rough_kernel_t), intent(in) :: kernel, comparison_kernel
      type(rough_mc_config_t), intent(in) :: config
      type(discrete_pde_control_t), intent(in) :: control
      integer, intent(in) :: days(:), expiry_indices(:)
      real(dp), intent(in) :: strikes(:)
      logical, intent(in) :: calls(:)
      type(rough_summary_t), intent(out) :: summary
      real(dp), allocatable, intent(out) :: level_reps(:, :, :), smooth(:, :), forwards(:, :)
      real(dp), intent(out) :: minimum
      type(history_prep_t), allocatable :: preps(:)
      type(history_prep_t) :: raw, sm, cv
      real(dp), allocatable :: z(:, :), out(:, :, :), other(:, :, :), fine(:, :), diff(:, :)
      integer, allocatable :: counts(:)
      real(dp) :: low, low2
      integer :: nl, level, grid, rep, block, begin, pairs, count, coarser, i, dl
      call validate_config(config)
      call validate_control(control, days, expiry_indices, strikes, calls, config)
      if (comparison_kernel%h /= kernel%h .or. (same_kernel(comparison_kernel, kernel) .and. kernel%h < 0.5_dp)) &
         error stop 'An independent smoothing kernel comparison is required'
      nl = size(config%grids)
      allocate (preps(nl))
      do i = 1, nl
         preps(i) = prepare_history(params, kernel, 1.0_dp/(365.0_dp*config%grids(i)))
      end do
      raw = prepare_history(params, kernel, 1.0_dp/(365.0_dp*config%grids(nl)), tilt=0.0_dp)
      sm = prepare_history(params, comparison_kernel, 1.0_dp/(365.0_dp*config%grids(nl)))
      cv = prepare_history(control%params, classical_kernel(), 1.0_dp/(365.0_dp*control%steps_per_day))
      allocate (level_reps(nl, config%replicates, size(strikes)), smooth(config%replicates, size(strikes)), &
                forwards(config%replicates, size(days)))
      level_reps = 0.0_dp; smooth = 0.0_dp; forwards = 0.0_dp
      minimum = huge(1.0_dp)
      counts = [config%pairs, config%raw_pairs]
      dl = days(size(days))
      do level = 0, nl
         count = counts(level + 1)
         grid = config%grids(min(level + 1, nl))
         do rep = 1, config%replicates
            block = 0
            do begin = 0, count - 1, config%chunk_pairs
               pairs = min(config%chunk_pairs, count - begin)
               z = normal_block(config, dl, level, rep, block, grid, pairs)
               if (level == nl) then
                  call simulate_history(raw, z, days*grid, out, low)
                  do i = 1, size(days)
                     forwards(rep, i) = forwards(rep, i) + sum(raw_forward(out(1, i, :), out(2, i, :), params%rho()))/(2*count)
                  end do
               else
                  call simulate_history(preps(level + 1), z, days*grid, out, low)
                  fine = prices_from_states(out, params%rho(), expiry_indices, strikes, calls)
                  if (level > 0) then
                     coarser = config%grids(level)
                     call simulate_history(preps(level), aggregate_normal(z, grid, coarser), days*coarser, other, low2)
                     diff = fine - prices_from_states(other, params%rho(), expiry_indices, strikes, calls)
                  else
                     coarser = control%steps_per_day
                     call simulate_history(cv, aggregate_normal(z, grid, coarser), days*coarser, other, low2)
                     diff = fine - prices_from_states(other, control%params%rho(), expiry_indices, strikes, calls)
                     diff = diff + spread(control%means, 2, size(diff, 2))
                  end if
                  low = min(low, low2)
                  level_reps(level + 1, rep, :) = level_reps(level + 1, rep, :) + sum(diff, dim=2)/(2*count)
                  if (level == nl - 1) then
                     call simulate_history(sm, z, days*grid, other, low2)
                     smooth(rep, :) = smooth(rep, :) + sum(fine - prices_from_states(other, params%rho(), expiry_indices, &
                                                                                     strikes, calls), dim=2)/(2*count)
                     low = min(low, low2)
                  end if
               end if
               minimum = min(minimum, low)
               block = block + 1
            end do
         end do
      end do
      summary = summarize_replicates(level_reps, smooth, forwards, control%allowance)
   end subroutine sample_multilevel

   ! ---------------------------------------------------------------- pricer

   !> integer-day maturities, one-based expiry index, K/F, call flags and PV scales per quote
   subroutine chain_coordinates(chain, days, expiry, strikes, calls, scales, sizes)
      type(option_chain_t), intent(in) :: chain
      integer, allocatable, intent(out) :: days(:), expiry(:), sizes(:)
      real(dp), allocatable, intent(out) :: strikes(:), scales(:)
      logical, allocatable, intent(out) :: calls(:)
      real(dp), allocatable :: d(:)
      integer :: j, i_
      d = chain%ttms*365.0_dp
      if (any(abs(d - anint(d)) > 1e-9_dp)) error stop 'Increasing positive integer-day ACT/365 maturities required'
      days = nint(d)
      allocate (expiry(0), strikes(0), calls(0), scales(0), sizes(size(days)))
      do j = 1, size(days)
         associate (k => chain%strikes_ttms(j)%v, kind => chain%optiontypes_ttms(j)%v)
            if (any(kind /= 'C' .and. kind /= 'P') .or. any(k <= 0.0_dp)) &
               error stop 'Positive forwards/strikes/discounts and European C/P quotes required'
            strikes = [strikes, k/chain%forwards(j)]
            calls = [calls, kind == 'C']
            expiry = [expiry, (j, i_ = 1, size(k))]
            scales = [scales, (chain%forwards(j)*chain%discfactors(j), i_ = 1, size(k))]
            sizes(j) = size(k)
         end associate
      end do
   end subroutine chain_coordinates

   !> price a chain: constant volatility without noise, the nonlinear PDE for H = 1/2, else
   !> the configured multilevel estimator (requires kernels, allocation and control)
   function pr_price_chain_result(self, chain, params) result(res)
      class(rough_logsv_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(rough_logsv_params_t), intent(in) :: params
      type(rough_pricing_result_t) :: res
      integer, allocatable :: days(:), expiry(:), sizes(:)
      real(dp), allocatable :: strikes(:), scales(:), price(:), u(:), w(:), root(:), dd(:)
      logical, allocatable :: calls(:)
      complex(dp), allocatable :: tr(:, :), z(:)
      integer :: j, q, start
      call validate_rough_params(params)
      if (params%martingale_margin() < 0.0_dp) &
         error stop 'Bounded option estimator requires kappa2 >= beta; use raw diagnostics separately'
      call chain_coordinates(chain, days, expiry, strikes, calls, scales, sizes)
      if (params%vartheta() == 0.0_dp) then
         if (params%theta /= params%sigma0 .and. (params%kappa1 /= 0.0_dp .or. params%kappa2 /= 0.0_dp)) &
            error stop 'Zero-noise pricing currently requires constant volatility'
         root = params%sigma0*sqrt(chain%ttms(expiry))
         dd = -log(strikes)/root + root/2.0_dp
         price = ncdf_exact(dd) - strikes*ncdf_exact(dd - root) - merge(0.0_dp, 1.0_dp - strikes, calls)
         res%summary%price = price
         res%summary%standard_error = 0.0_dp*price
         res%summary%price_halfwidth = 0.0_dp*price
         res%summary%raw_forward = [(1.0_dp, j = 1, size(days))]
         res%method = 'constant_volatility'
         res%has_standard_errors = .true.
      else if (params%h == 0.5_dp) then
         if (self%has_kernel) then
            if (.not. same_kernel(self%kernel, classical_kernel())) error stop 'H=0.5 uses the exact constant kernel'
         end if
         call classical_contour(self%pde_config%degree, self%pde_config%cutoff, u, w)
         z = cmplx(0.5_dp, -u, dp)
         tr = classical_transforms(classical_from_params(params), z, days, self%pde_config%subdivisions, &
                                   self%pde_config%halfwidth, self%pde_config%steps_per_day, self%pde_config%gauge)
         allocate (price(size(strikes)))
         do q = 1, size(strikes)
            price(q:q) = classical_calls(u, w, tr(expiry(q), :), strikes(q:q)) - merge(0.0_dp, 1.0_dp - strikes(q), calls(q))
         end do
         if (.not. all(is_finite(price))) error stop 'Nonfinite classical PDE prices'
         res%summary%price = price
         res%method = 'nonlinear_classical_pde'
      else
         if (.not. self%has_kernel .or. .not. self%has_control .or. .not. allocated(self%mc_config%grids)) &
            error stop 'Rough pricing requires explicit kernels, allocation and validated discrete control'
         call sample_multilevel(params, self%kernel, self%comparison_kernel, self%mc_config, self%control, days, expiry, &
                                strikes, calls, res%summary, res%level_replicates, res%smoothing_replicates, &
                                res%forward_replicates, res%minimum_sigma)
         res%method = 'history_multilevel_conditional'
         res%has_standard_errors = .true.
      end if
      allocate (res%prices(size(sizes)))
      if (res%has_standard_errors) allocate (res%standard_errors(size(sizes)))
      start = 0
      do j = 1, size(sizes)
         res%prices(j)%v = res%summary%price(start + 1:start + sizes(j))*scales(start + 1:start + sizes(j))
         if (res%has_standard_errors) res%standard_errors(j)%v = res%summary%standard_error(start + 1:start + sizes(j))* &
                                                                  scales(start + 1:start + sizes(j))
         start = start + sizes(j)
      end do
   end function pr_price_chain_result

   function pr_price_chain(self, chain, params) result(prices)
      class(rough_logsv_pricer_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      type(rough_logsv_params_t), intent(in) :: params
      type(vec_t), allocatable :: prices(:)
      type(rough_pricing_result_t) :: r
      r = self%price_chain_result(chain, params)
      prices = r%prices
   end function pr_price_chain

end module svm_rough_logsv
