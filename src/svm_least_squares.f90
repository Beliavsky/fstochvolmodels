!> Bound-constrained nonlinear least squares, min 0.5 |r(x)|^2 over lb <= x <= ub, for the
!> calibrations that call scipy.optimize.least_squares (method 'trf', 2-point Jacobian).
!>
!> This is a projected Levenberg-Marquardt method with Marquardt diagonal scaling and a
!> gain-ratio update of the damping, not a port of scipy's trust-region-reflective
!> iterations: fits agree with Python at the optimum to within the solver tolerances. The
!> interface follows scipy: forward-difference Jacobians with relative step sqrt(eps),
!> ftol, xtol and gtol stopping rules (gtol on the projected gradient), max_nfev counting
!> residual evaluations other than those of the Jacobian, and the result's success, status,
!> nfev, cost, fun, jac and active_mask.
module svm_least_squares
   use svm_kinds, only: dp, is_finite
   implicit none
   private

   !> residual vector r(x)
   type, abstract, public :: residual_function_t
   contains
      procedure(residual_iface), deferred :: residual
   end type residual_function_t

   abstract interface
      function residual_iface(self, x) result(r)
         import :: residual_function_t, dp
         class(residual_function_t), intent(inout) :: self
         real(dp), intent(in) :: x(:)
         real(dp), allocatable :: r(:)
      end function residual_iface
   end interface

   !> least_squares result: status 0 = evaluation budget exhausted, 1 = gtol, 2 = ftol, 3 = xtol
   type, public :: least_squares_result_t
      real(dp), allocatable :: x(:), fun(:), jac(:, :)
      real(dp) :: cost = 0.0_dp
      integer :: nfev = 0, njev = 0, status = 0
      logical :: success = .false.
      integer, allocatable :: active_mask(:)
      character(len=:), allocatable :: message
   end type least_squares_result_t

   public :: least_squares, condition_number

contains

   !> forward-difference Jacobian at x (scipy '2-point', reversed at an upper bound)
   function fd_jacobian(fn, x, r0, lb, ub) result(jac)
      class(residual_function_t), intent(inout) :: fn
      real(dp), intent(in) :: x(:), r0(:), lb(:), ub(:)
      real(dp) :: jac(size(r0), size(x))
      real(dp) :: xh(size(x)), h
      real(dp), allocatable :: rh(:)
      integer :: j
      do j = 1, size(x)
         h = sqrt(epsilon(1.0_dp))*sign(1.0_dp, x(j))*max(1.0_dp, abs(x(j)))
         if (x(j) + h > ub(j) .or. x(j) + h < lb(j)) h = -h
         xh = x
         xh(j) = x(j) + h
         h = xh(j) - x(j)
         rh = fn%residual(xh)
         jac(:, j) = (rh - r0)/h
      end do
   end function fd_jacobian

   !> solve the small symmetric positive definite system a x = b by Cholesky
   function spd_solve(a, b) result(x)
      real(dp), intent(in) :: a(:, :), b(:)
      real(dp) :: x(size(b)), l(size(b), size(b)), s
      integer :: n, i, j
      n = size(b)
      l = 0.0_dp
      do j = 1, n
         s = a(j, j) - sum(l(j, 1:j - 1)**2)
         if (s <= 0.0_dp) s = tiny(1.0_dp)
         l(j, j) = sqrt(s)
         do i = j + 1, n
            l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
         end do
      end do
      do i = 1, n
         x(i) = (b(i) - sum(l(i, 1:i - 1)*x(1:i - 1)))/l(i, i)
      end do
      do i = n, 1, -1
         x(i) = (x(i) - sum(l(i + 1:n, i)*x(i + 1:n)))/l(i, i)
      end do
   end function spd_solve

   !> gradient components that can still decrease the cost inside the box
   function projected_gradient(g, x, lb, ub) result(p)
      real(dp), intent(in) :: g(:), x(:), lb(:), ub(:)
      real(dp) :: p(size(g))
      p = g
      where (x <= lb .and. g > 0.0_dp) p = 0.0_dp
      where (x >= ub .and. g < 0.0_dp) p = 0.0_dp
   end function projected_gradient

   !> minimize 0.5 |fn(x)|^2 on [lb, ub] from x0 (defaults: tolerances 1e-8, max_nfev 100 n)
   function least_squares(fn, x0, lb, ub, ftol, xtol, gtol, max_nfev) result(res)
      class(residual_function_t), intent(inout) :: fn
      real(dp), intent(in) :: x0(:), lb(:), ub(:)
      real(dp), intent(in), optional :: ftol, xtol, gtol
      integer, intent(in), optional :: max_nfev
      type(least_squares_result_t) :: res
      real(dp), allocatable :: x(:), r(:), jac(:, :), a(:, :), g(:), dx(:), xn(:), rn(:), d(:)
      real(dp) :: ft, xt, gt, cost, cost_new, lambda, predicted, rho, nu
      integer :: n, budget, i
      ft = 1e-8_dp; xt = 1e-8_dp; gt = 1e-8_dp
      if (present(ftol)) ft = ftol
      if (present(xtol)) xt = xtol
      if (present(gtol)) gt = gtol
      n = size(x0)
      budget = 100*n
      if (present(max_nfev)) budget = max_nfev
      if (size(lb) /= n .or. size(ub) /= n .or. any(lb >= ub)) error stop 'least_squares: invalid bounds'
      x = min(max(x0, lb), ub)
      r = fn%residual(x)
      res%nfev = 1
      cost = 0.5_dp*sum(r*r)
      jac = fd_jacobian(fn, x, r, lb, ub)
      res%njev = 1
      a = matmul(transpose(jac), jac)
      lambda = 1e-3_dp*max(maxval([(a(i, i), i = 1, n)]), tiny(1.0_dp))
      nu = 2.0_dp
      res%status = 0
      res%message = 'The maximum number of function evaluations is exceeded.'
      do
         g = matmul(transpose(jac), r)
         if (maxval(abs(projected_gradient(g, x, lb, ub))) <= gt) then
            res%status = 1
            res%message = '`gtol` termination condition is satisfied.'
            exit
         end if
         if (res%nfev >= budget) exit
         d = [(max(a(i, i), 1e-12_dp*max(1.0_dp, maxval([(a(i, i), i = 1, n)]))), i = 1, n)]
         block
            real(dp) :: m(n, n)
            m = a
            do i = 1, n
               m(i, i) = m(i, i) + lambda*d(i)
            end do
            dx = spd_solve(m, -g)
         end block
         xn = min(max(x + dx, lb), ub)
         dx = xn - x
         rn = fn%residual(xn)
         res%nfev = res%nfev + 1
         if (.not. all(is_finite(rn))) then
            lambda = lambda*nu
            nu = 2.0_dp*nu
            cycle
         end if
         cost_new = 0.5_dp*sum(rn*rn)
         predicted = -(dot_product(g, dx) + 0.5_dp*dot_product(dx, matmul(a, dx)))
         rho = -1.0_dp
         if (predicted > 0.0_dp) rho = (cost - cost_new)/predicted
         if (rho > 1e-4_dp .and. cost_new < cost) then
            if (cost - cost_new < ft*cost) then
               x = xn; r = rn; cost = cost_new
               res%status = 2
               res%message = '`ftol` termination condition is satisfied.'
               exit
            end if
            if (sqrt(sum(dx*dx)) < xt*(xt + sqrt(sum(xn*xn)))) then
               x = xn; r = rn; cost = cost_new
               res%status = 3
               res%message = '`xtol` termination condition is satisfied.'
               exit
            end if
            x = xn; r = rn; cost = cost_new
            jac = fd_jacobian(fn, x, r, lb, ub)
            res%njev = res%njev + 1
            a = matmul(transpose(jac), jac)
            lambda = lambda*max(1.0_dp/3.0_dp, 1.0_dp - (2.0_dp*rho - 1.0_dp)**3)
            nu = 2.0_dp
         else
            if (sqrt(sum(dx*dx)) < xt*(xt + sqrt(sum(x*x)))) then
               res%status = 3
               res%message = '`xtol` termination condition is satisfied.'
               exit
            end if
            lambda = lambda*nu
            nu = 2.0_dp*nu
         end if
      end do
      res%success = res%status > 0
      res%x = x
      res%fun = r
      res%cost = cost
      res%jac = jac
      allocate (res%active_mask(n))
      res%active_mask = 0
      where (x <= lb) res%active_mask = -1
      where (x >= ub) res%active_mask = 1
   end function least_squares

   !> 2-norm condition number of a matrix from the eigenvalues of its normal matrix
   real(dp) function condition_number(jac) result(c)
      real(dp), intent(in) :: jac(:, :)
      real(dp), allocatable :: a(:, :), w(:)
      real(dp) :: off, t, cs, sn, theta, app, aqq, apq, tmp
      integer :: n, p, q, k, sweep
      a = matmul(transpose(jac), jac)
      n = size(a, 1)
      do sweep = 1, 100
         off = 0.0_dp
         do q = 2, n
            off = off + sum(a(1:q - 1, q)**2)
         end do
         if (off <= (epsilon(1.0_dp)*max(1.0_dp, maxval(abs(a))))**2) exit
         do p = 1, n - 1
            do q = p + 1, n
               apq = a(p, q)
               if (apq == 0.0_dp) cycle
               app = a(p, p); aqq = a(q, q)
               theta = (aqq - app)/(2.0_dp*apq)
               t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
               cs = 1.0_dp/sqrt(t*t + 1.0_dp)
               sn = t*cs
               do k = 1, n
                  if (k == p .or. k == q) cycle
                  tmp = a(k, p)
                  a(k, p) = cs*tmp - sn*a(k, q)
                  a(k, q) = sn*tmp + cs*a(k, q)
                  a(p, k) = a(k, p)
                  a(q, k) = a(k, q)
               end do
               a(p, p) = app - t*apq
               a(q, q) = aqq + t*apq
               a(p, q) = 0.0_dp
               a(q, p) = 0.0_dp
            end do
         end do
      end do
      w = [(max(a(k, k), 0.0_dp), k = 1, n)]
      if (minval(w) <= 0.0_dp) then
         c = huge(1.0_dp)
      else
         c = sqrt(maxval(w)/minval(w))
      end if
   end function condition_number

end module svm_least_squares
