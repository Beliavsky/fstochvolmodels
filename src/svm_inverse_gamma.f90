!> One-maturity inverse-gamma/normal terminal law: V ~ IG(alpha, beta) and
!> X | V ~ N(q V, c V). The terminal asset is S_T = D F max(A + X, 0) with the shift A solved
!> from E[max(A + X, 0)] = 1/D, so calls and puts are one-dimensional normal positive-part
!> expectations integrated over a generalized Gauss-Laguerre rule for U = beta/V ~ Gamma(alpha, 1).
!>
!> Translates models/inverse_gamma/terminal.py (InverseGammaNormalParams,
!> InverseGammaNormalTerminalModel) and pricers/inverse_gamma_pricer.py. The quadrature
!> (scipy.special.roots_genlaguerre) uses the Golub-Welsch eigenvalues of the Jacobi
!> matrix by implicit QL, Newton steps on the Laguerre recurrence, and weights
!> proportional to x / L_{n-1}(x)^2 at the roots, normalized to unit sum.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_inverse_gamma
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, ncdf_exact
   use svm_option_chain, only: option_chain_t
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp

   !> InverseGammaNormalParams
   type, public :: inverse_gamma_params_t
      real(dp) :: alpha = 3.0_dp, beta = 1.0_dp, c = 1.0_dp, q = 0.0_dp, ttm = 1.0_dp
   end type inverse_gamma_params_t

   !> InverseGammaNormalTerminalModel: build with new_inverse_gamma_model
   type, public :: inverse_gamma_model_t
      type(inverse_gamma_params_t) :: params
      integer :: quadrature_order = 256
      real(dp), allocatable :: weights(:), variances(:), stdevs(:), conditional_means(:)
      real(dp) :: mean_mixing_variance = 0.0_dp
   contains
      procedure :: expect_positive => ig_expect_positive
      procedure :: martingale_shift => ig_martingale_shift
      procedure :: default_probability => ig_default_probability
      procedure :: price_european => ig_price_european
      procedure :: implied_vols => ig_implied_vols
   end type inverse_gamma_model_t

   public :: gen_laguerre_rule, gamma_precision_rule, normal_positive_part, new_inverse_gamma_model
   public :: inverse_gamma_price_chain

contains

   ! ---------------------------------------------------------------- quadrature

   !> eigenvalues of the symmetric tridiagonal matrix (d, e) by implicit QL with Wilkinson
   !> shifts; e(i) couples rows i and i+1. d is overwritten by the sorted eigenvalues.
   subroutine tridiagonal_eigenvalues(d, e)
      real(dp), intent(inout) :: d(:)
      real(dp), intent(in) :: e(:)
      real(dp), allocatable :: f(:)
      real(dp) :: g, r, s, c, p, b, dd, tmp
      integer :: n, l, m, i, it, j
      logical :: underflow
      n = size(d)
      allocate (f(n))
      f = 0.0_dp
      if (n > 1) f(1:n - 1) = e(1:n - 1)
      do l = 1, n
         it = 0
         do
            do m = l, n - 1
               dd = abs(d(m)) + abs(d(m + 1))
               if (abs(f(m)) <= epsilon(1.0_dp)*dd) exit
            end do
            if (m == l) exit
            it = it + 1
            if (it > 60) error stop 'tridiagonal_eigenvalues: no convergence'
            g = (d(l + 1) - d(l))/(2.0_dp*f(l))
            r = hypot(g, 1.0_dp)
            g = d(m) - d(l) + f(l)/(g + sign(r, g))
            s = 1.0_dp
            c = 1.0_dp
            p = 0.0_dp
            underflow = .false.
            do i = m - 1, l, -1
               tmp = s*f(i)
               b = c*f(i)
               r = hypot(tmp, g)
               f(i + 1) = r
               if (r == 0.0_dp) then
                  d(i + 1) = d(i + 1) - p
                  f(m) = 0.0_dp
                  underflow = .true.
                  exit
               end if
               s = tmp/r
               c = g/r
               g = d(i + 1) - p
               r = (d(i) - g)*s + 2.0_dp*c*b
               p = s*r
               d(i + 1) = g + p
               g = c*r - b
            end do
            if (underflow) cycle
            d(l) = d(l) - p
            f(l) = g
            f(m) = 0.0_dp
         end do
      end do
      ! insertion sort
      do i = 2, n
         tmp = d(i)
         j = i - 1
         do while (j >= 1)
            if (d(j) <= tmp) exit
            d(j + 1) = d(j)
            j = j - 1
         end do
         d(j + 1) = tmp
      end do
   end subroutine tridiagonal_eigenvalues

   !> L_n^(a)(x) and L_{n-1}^(a)(x) by the three-term recurrence, rescaled to avoid
   !> overflow; log_scale is the log of the common factor removed
   pure subroutine laguerre_pair(n, a, x, ln, lnm1, log_scale)
      integer, intent(in) :: n
      real(dp), intent(in) :: a, x
      real(dp), intent(out) :: ln, lnm1, log_scale
      real(dp) :: p0, p1, p2, big
      integer :: k
      log_scale = 0.0_dp
      p0 = 1.0_dp
      p1 = 1.0_dp + a - x
      if (n == 1) then
         ln = p1
         lnm1 = p0
         return
      end if
      do k = 1, n - 1
         p2 = ((2.0_dp*k + 1.0_dp + a - x)*p1 - (k + a)*p0)/(k + 1.0_dp)
         p0 = p1
         p1 = p2
         big = max(abs(p0), abs(p1))
         if (big > 1.0e100_dp) then
            p0 = p0/big
            p1 = p1/big
            log_scale = log_scale + log(big)
         end if
      end do
      ln = p1
      lnm1 = p0
   end subroutine laguerre_pair

   !> generalized Gauss-Laguerre nodes and normalized weights for weight x^a exp(-x)
   subroutine gen_laguerre_rule(n, a, nodes, weights)
      integer, intent(in) :: n
      real(dp), intent(in) :: a
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      real(dp), allocatable :: e(:), logw(:)
      real(dp) :: ln, lnm1, scale, dl, step
      integer :: i, it
      if (n < 1) error stop 'gen_laguerre_rule: n must be positive'
      allocate (nodes(n), e(max(n - 1, 1)), logw(n), weights(n))
      do i = 1, n
         nodes(i) = 2.0_dp*(i - 1) + a + 1.0_dp
      end do
      do i = 1, n - 1
         e(i) = sqrt(real(i, dp)*(real(i, dp) + a))
      end do
      call tridiagonal_eigenvalues(nodes, e)
      do i = 1, n
         ! Newton polish: L_n' (x) = (n L_n - (n + a) L_{n-1}) / x
         do it = 1, 4
            call laguerre_pair(n, a, nodes(i), ln, lnm1, scale)
            dl = (n*ln - (n + a)*lnm1)/nodes(i)
            if (dl == 0.0_dp) exit
            step = ln/dl
            nodes(i) = nodes(i) - step
            if (abs(step) <= 2.0_dp*epsilon(1.0_dp)*nodes(i)) exit
         end do
         call laguerre_pair(n, a, nodes(i), ln, lnm1, scale)
         logw(i) = log(nodes(i)) - 2.0_dp*(log(abs(lnm1)) + scale)
      end do
      weights = exp(logw - maxval(logw))
      weights = weights/sum(weights)
   end subroutine gen_laguerre_rule

   !> quadrature for U ~ Gamma(alpha, 1): nodes and unit-sum weights (_gamma_precision_rule)
   subroutine gamma_precision_rule(alpha, order, nodes, weights)
      real(dp), intent(in) :: alpha
      integer, intent(in) :: order
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      call gen_laguerre_rule(order, alpha - 1.0_dp, nodes, weights)
      if (.not. all(is_finite(nodes)) .or. any(nodes <= 0.0_dp) .or. .not. all(is_finite(weights)) .or. &
          any(weights < 0.0_dp)) error stop 'generalized Gauss-Laguerre quadrature failed for these parameters'
   end subroutine gamma_precision_rule

   !> E[(mean + stdev Z)^+] with an asymptotic Gaussian left tail beyond 8 standard deviations
   elemental real(dp) function normal_positive_part(mean, stdev) result(v)
      real(dp), intent(in) :: mean, stdev
      real(dp) :: d, z, inv2, mills
      d = mean/stdev
      if (abs(d) <= 8.0_dp) then
         v = exp(-0.5_dp*d*d)/sqrt(2.0_dp*pi) + d*ncdf_exact(d)
      else if (d > 8.0_dp) then
         v = d
      else
         z = -d
         inv2 = 1.0_dp/(z*z)
         mills = inv2*(1.0_dp + inv2*(-3.0_dp + inv2*(15.0_dp + inv2*(-105.0_dp + 945.0_dp*inv2))))
         v = exp(-0.5_dp*z*z)*mills/sqrt(2.0_dp*pi)
      end if
      v = max(stdev*v, 0.0_dp)
   end function normal_positive_part

   ! ---------------------------------------------------------------- model

   function new_inverse_gamma_model(params, quadrature_order) result(m)
      type(inverse_gamma_params_t), intent(in) :: params
      integer, intent(in), optional :: quadrature_order
      type(inverse_gamma_model_t) :: m
      real(dp), allocatable :: nodes(:)
      if (.not. (is_finite(params%alpha) .and. is_finite(params%beta) .and. is_finite(params%c) .and. &
                 is_finite(params%q) .and. is_finite(params%ttm))) error stop 'inverse gamma: parameters must be finite'
      if (params%alpha <= 1.0_dp) error stop 'inverse gamma: alpha must be greater than one'
      if (params%beta <= 0.0_dp .or. params%c <= 0.0_dp .or. params%ttm <= 0.0_dp) &
         error stop 'inverse gamma: beta, c and ttm must be positive'
      m%params = params
      if (present(quadrature_order)) m%quadrature_order = quadrature_order
      if (m%quadrature_order < 2) error stop 'quadrature_order must be an integer of at least two'
      call gamma_precision_rule(params%alpha, m%quadrature_order, nodes, m%weights)
      m%variances = params%beta/nodes
      m%stdevs = sqrt(params%c*m%variances)
      m%conditional_means = params%q*m%variances
      m%mean_mixing_variance = params%beta/(params%alpha - 1.0_dp)
      if (.not. all(is_finite(m%variances)) .or. .not. all(is_finite(m%stdevs)) .or. &
          .not. all(is_finite(m%conditional_means))) error stop 'inverse gamma: params produce non-finite quadrature state'
   end function new_inverse_gamma_model

   !> E[max(intercept + sign X, 0)]
   real(dp) function ig_expect_positive(self, intercept, shock_sign) result(v)
      class(inverse_gamma_model_t), intent(in) :: self
      real(dp), intent(in) :: intercept
      real(dp), intent(in), optional :: shock_sign
      real(dp) :: s
      s = 1.0_dp
      if (present(shock_sign)) s = shock_sign
      v = sum(normal_positive_part(intercept + s*self%conditional_means, self%stdevs)*self%weights)
   end function ig_expect_positive

   !> prepaid-forward shift A solving E[max(A + X, 0)] = 1/discfactor (bracket and Brent)
   real(dp) function ig_martingale_shift(self, discfactor) result(shift)
      class(inverse_gamma_model_t), intent(in) :: self
      real(dp), intent(in) :: discfactor
      real(dp) :: target, center, radius, lower, upper, fl, fu
      integer :: k
      if (.not. is_finite(discfactor) .or. discfactor <= 0.0_dp) error stop 'discfactor must be finite and positive'
      target = 1.0_dp/discfactor
      center = target - self%params%q*self%mean_mixing_variance
      radius = max(1.0_dp, abs(center), sqrt(self%params%c*self%mean_mixing_variance))
      do k = 1, 128
         lower = center - radius
         upper = center + radius
         fl = self%expect_positive(lower) - target
         fu = self%expect_positive(upper) - target
         if (fl <= 0.0_dp .and. 0.0_dp <= fu) exit
         radius = 2.0_dp*radius
         if (.not. is_finite(radius) .or. k == 128) error stop 'could not bracket the martingale shift'
      end do
      shift = brent_root(lower, upper, fl, fu)
   contains
      real(dp) function brent_root(a0, b0, fa0, fb0) result(b)
         real(dp), intent(in) :: a0, b0, fa0, fb0
         real(dp) :: a, c, d, e, fa, fb, fc, tol, m, p, q, r, s
         integer :: it
         a = a0; b = b0; fa = fa0; fb = fb0
         c = a; fc = fa; d = b - a; e = d
         do it = 1, 200
            if (fb*fc > 0.0_dp) then
               c = a; fc = fa; d = b - a; e = d
            end if
            if (abs(fc) < abs(fb)) then
               a = b; b = c; c = a
               fa = fb; fb = fc; fc = fa
            end if
            tol = 2.0_dp*epsilon(1.0_dp)*abs(b) + 0.5_dp*1.0e-13_dp
            m = 0.5_dp*(c - b)
            if (abs(m) <= tol .or. fb == 0.0_dp) return
            if (abs(e) >= tol .and. abs(fa) > abs(fb)) then
               s = fb/fa
               if (a == c) then
                  p = 2.0_dp*m*s
                  q = 1.0_dp - s
               else
                  q = fa/fc
                  r = fb/fc
                  p = s*(2.0_dp*m*q*(q - r) - (b - a)*(r - 1.0_dp))
                  q = (q - 1.0_dp)*(r - 1.0_dp)*(s - 1.0_dp)
               end if
               if (p > 0.0_dp) then
                  q = -q
               else
                  p = -p
               end if
               if (2.0_dp*p < min(3.0_dp*m*q - abs(tol*q), abs(e*q))) then
                  e = d
                  d = p/q
               else
                  d = m
                  e = m
               end if
            else
               d = m
               e = m
            end if
            a = b
            fa = fb
            if (abs(d) > tol) then
               b = b + d
            else
               b = b + sign(tol, m)
            end if
            fb = self%expect_positive(b) - target
         end do
      end function brent_root
   end function ig_martingale_shift

   !> terminal zero-price mass
   real(dp) function ig_default_probability(self, discfactor) result(p)
      class(inverse_gamma_model_t), intent(in) :: self
      real(dp), intent(in) :: discfactor
      real(dp) :: shift
      shift = self%martingale_shift(discfactor)
      p = dot_product(self%weights, ncdf_exact((-shift - self%conditional_means)/self%stdevs))
   end function ig_default_probability

   subroutine check_slice(self, chain)
      class(inverse_gamma_model_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      if (size(chain%ttms) /= 1) error stop 'inverse gamma: one maturity required'
      if (chain%ttms(1) /= self%params%ttm) error stop 'inverse gamma: slice ttm must exactly match params%ttm'
      if (any(chain%optiontypes_ttms(1)%v /= 'C' .and. chain%optiontypes_ttms(1)%v /= 'P')) &
         error stop 'inverse gamma model supports C/P only; inverse IC/IP settlement is not implemented'
   end subroutine check_slice

   !> discounted calls and puts of a one-slice chain
   function ig_price_european(self, chain) result(prices)
      class(inverse_gamma_model_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      real(dp), allocatable :: prices(:)
      real(dp) :: d, prepaid, shift, floor_adjustment, k
      integer :: j
      call check_slice(self, chain)
      d = chain%discfactors(1)
      prepaid = d*chain%forwards(1)
      shift = self%martingale_shift(d)
      floor_adjustment = self%expect_positive(-shift, -1.0_dp)
      allocate (prices(size(chain%strikes_ttms(1)%v)))
      do j = 1, size(prices)
         k = chain%strikes_ttms(1)%v(j)/prepaid
         if (chain%optiontypes_ttms(1)%v(j) == 'C') then
            prices(j) = self%expect_positive(shift - k)
         else
            prices(j) = self%expect_positive(k - shift, -1.0_dp) - floor_adjustment
         end if
      end do
      prices = d*prepaid*prices
   end function ig_price_european

   !> Black implied vols of the one-slice prices
   function ig_implied_vols(self, chain) result(vols)
      class(inverse_gamma_model_t), intent(in) :: self
      type(option_chain_t), intent(in) :: chain
      real(dp), allocatable :: vols(:)
      type(vec_t) :: p(1)
      type(vec_t), allocatable :: v(:)
      p(1)%v = self%price_european(chain)
      v = chain%compute_model_ivols_from_chain_data(p)
      vols = v(1)%v
   end function ig_implied_vols

   !> InverseGammaNormalPricer.price_chain: one maturity
   function inverse_gamma_price_chain(chain, params, quadrature_order) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(inverse_gamma_params_t), intent(in) :: params
      integer, intent(in), optional :: quadrature_order
      type(vec_t), allocatable :: prices(:)
      type(inverse_gamma_model_t) :: m
      if (size(chain%ttms) /= 1) error stop 'InverseGammaNormalPricer requires a single maturity'
      m = new_inverse_gamma_model(params, quadrature_order)
      allocate (prices(1))
      prices(1)%v = m%price_european(chain)
   end function inverse_gamma_price_chain

end module svm_inverse_gamma
