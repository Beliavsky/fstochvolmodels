!> Bound- and inequality-constrained minimization by SLSQP, mirroring
!> scipy.optimize.minimize(method='SLSQP', bounds=..., constraints=...) as called by
!> the StochVolModels calibrations (ftol = 1e-8, maxiter = 100).
!>
!> Gradients are forward differences with scipy's absolute step 1.4901161193847656e-8,
!> reversed in sign when the forward step would leave the box, like
!> scipy.optimize._numdiff.approx_derivative('2-point').
!>
!> The optimizer is the modern Fortran edition of SLSQP by Jacob Williams
!> (https://github.com/jacobwilliams/slsqp, BSD-3-Clause, src/slsqp/LICENSE), a
!> refactoring of D. Kraft's original code (ACM TOMS 733), which scipy also wraps.
module svm_optimize
   use svm_kinds, only: dp, is_finite
   use slsqp_module, only: slsqp_solver
   use slsqp_kinds, only: wp
   implicit none
   private

   !> objective with optional inequality constraints c(x) >= 0
   type, abstract, public :: objective_t
      integer :: n_constraints = 0
      integer :: n_evals = 0
      logical :: has_gradient = .false.   !< use fg for the objective gradient (scipy jac=True)
      real(dp) :: fd_step = 1.4901161193847656e-08_dp   !< forward-difference step (scipy options eps)
   contains
      procedure(f_iface), deferred :: f
      procedure :: c => default_constraints
      procedure :: fg => default_fg
   end type objective_t

   abstract interface
      function f_iface(self, x) result(fx)
         import :: objective_t, dp
         class(objective_t), intent(inout) :: self
         real(dp), intent(in) :: x(:)
         real(dp) :: fx
      end function f_iface
   end interface

   type, extends(slsqp_solver) :: slsqp_ctx_t
      class(objective_t), pointer :: obj => null()
      real(dp), allocatable :: lb(:), ub(:)
   end type slsqp_ctx_t

   real(dp), parameter, public :: FD_EPSILON = 1.4901161193847656e-08_dp

   public :: minimize_slsqp

contains

   function default_constraints(self, x) result(cx)
      class(objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: cx(:)
      allocate (cx(self%n_constraints))
      cx = 0.0_dp
   end function default_constraints

   !> objective and gradient; override when has_gradient is set
   subroutine default_fg(self, x, fx, g)
      class(objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: fx, g(:)
      fx = self%f(x)
      g = 0.0_dp
      error stop 'objective_t: has_gradient requires an fg override'
   end subroutine default_fg

   subroutine slsqp_func(me, x, f, c)
      class(slsqp_solver), intent(inout) :: me
      real(wp), dimension(:), intent(in) :: x
      real(wp), intent(out) :: f
      real(wp), dimension(:), intent(out) :: c
      real(dp) :: xc(size(x))
      select type (me)
      class is (slsqp_ctx_t)
         xc = min(max(x, me%lb), me%ub)   ! scipy clips trial points to the bounds
         f = me%obj%f(xc)
         me%obj%n_evals = me%obj%n_evals + 1
         if (me%obj%n_constraints > 0) c = me%obj%c(xc)
      end select
   end subroutine slsqp_func

   subroutine slsqp_grad(me, x, g, a)
      class(slsqp_solver), intent(inout) :: me
      real(wp), dimension(:), intent(in) :: x
      real(wp), dimension(:), intent(out) :: g
      real(wp), dimension(:, :), intent(out) :: a
      real(dp) :: x0(size(x)), xh(size(x)), f0, fh, h
      real(dp), allocatable :: c0(:), ch(:)
      integer :: i, m
      select type (me)
      class is (slsqp_ctx_t)
         m = me%obj%n_constraints
         x0 = min(max(x, me%lb), me%ub)
         if (me%obj%has_gradient) then
            call me%obj%fg(x0, f0, g)
         else
            f0 = me%obj%f(x0)
         end if
         me%obj%n_evals = me%obj%n_evals + 1
         if (m > 0) c0 = me%obj%c(x0)
         if (me%obj%has_gradient .and. m == 0) return
         do i = 1, size(x)
            h = me%obj%fd_step
            if (x0(i) + h > me%ub(i) .and. x0(i) - h >= me%lb(i)) h = -h
            xh = x0
            xh(i) = x0(i) + h
            h = xh(i) - x0(i)
            if (.not. me%obj%has_gradient) then
               fh = me%obj%f(xh)
               me%obj%n_evals = me%obj%n_evals + 1
               g(i) = (fh - f0)/h
            end if
            if (m > 0) then
               ch = me%obj%c(xh)
               a(1:m, i) = (ch - c0)/h
            end if
         end do
      end select
   end subroutine slsqp_grad

   !> minimize obj%f over lb <= x <= ub subject to obj%c(x) >= 0; x is the start on
   !> input and the solution on output. istat = 0 on convergence (SLSQP mode).
   subroutine minimize_slsqp(obj, x, lb, ub, istat, iterations, message, acc, max_iter, verbose)
      class(objective_t), intent(inout), target :: obj
      real(dp), intent(inout) :: x(:)
      real(dp), intent(in) :: lb(:), ub(:)
      integer, intent(out) :: istat
      integer, intent(out), optional :: iterations
      character(len=:), allocatable, intent(out), optional :: message
      real(dp), intent(in), optional :: acc
      integer, intent(in), optional :: max_iter
      logical, intent(in), optional :: verbose
      type(slsqp_ctx_t) :: solver
      logical :: ok, verb
      real(dp) :: acc_
      integer :: mi, iters
      character(len=:), allocatable :: msg
      acc_ = 1.0e-8_dp; mi = 100; verb = .false.
      if (present(acc)) acc_ = acc
      if (present(max_iter)) mi = max_iter
      if (present(verbose)) verb = verbose
      x = min(max(x, lb), ub)
      call solver%initialize(n=size(x), m=obj%n_constraints, meq=0, max_iter=mi, acc=acc_, f=slsqp_func, &
                             g=slsqp_grad, xl=lb, xu=ub, status_ok=ok, linesearch_mode=1, &
                             iprint=merge(6, 0, verb), report_msg=silent_msg)
      if (.not. ok) error stop 'minimize_slsqp: invalid SLSQP setup'
      ! set the context after initialize, whose intent(out) destroy resets extended components
      solver%obj => obj
      solver%lb = lb
      solver%ub = ub
      call solver%optimize(x, istat, iters, msg)
      x = min(max(x, lb), ub)
      if (present(iterations)) iterations = iters
      if (present(message)) message = msg
      if (verb) write (*, '(a,a,a,i0,a,i0)') 'SLSQP: ', msg, '; iterations: ', iters, &
         '; function evaluations: ', obj%n_evals
      if (.not. all(is_finite(x))) istat = -999
   end subroutine minimize_slsqp

   subroutine silent_msg(me, str)
      class(slsqp_solver), intent(inout) :: me
      character(len=*), intent(in) :: str
   end subroutine silent_msg

end module svm_optimize
