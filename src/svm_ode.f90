!> Adaptive explicit Runge-Kutta 5(4) (Dormand-Prince) integrator for complex
!> autonomous or non-autonomous systems y' = f(t, y).
!>
!> Step-size selection, error norm and acceptance logic replicate
!> scipy.integrate.solve_ivp(method='RK45'), which the Python code calls with its default
!> tolerances rtol = 1e-3 and atol = 1e-6, so that results agree with the Python package.
!>
!> J. R. Dormand and P. J. Prince (1980), A family of embedded Runge-Kutta formulae,
!> Journal of Computational and Applied Mathematics 6(1), 19-26.
!> E. Hairer, S. P. Norsett, G. Wanner, Solving Ordinary Differential Equations I, Sec. II.4.
!>
!> solve_bdf is a port of scipy.integrate.solve_ivp(method='BDF') with an analytic Jacobian:
!> the variable-order (1 to 5) quasi-constant-step NDF method with simplified Newton
!> iterations, error-based step and order selection and the same initial step, so that its
!> steps follow scipy's (scipy/integrate/_ivp/bdf.py, BSD-3-Clause). Systems supply the
!> Jacobian by overriding ode_system_t%jacobian (the default uses forward differences).
!> L. F. Shampine, M. W. Reichelt (1997), The MATLAB ODE suite, SIAM J. Sci. Comput. 18(1).
module svm_ode
   use svm_kinds, only: dp
   implicit none
   private

   !> right-hand side of y' = f(t, y)
   type, abstract, public :: ode_system_t
   contains
      procedure(rhs_iface), deferred :: rhs
      procedure :: jacobian => default_jacobian
   end type ode_system_t

   abstract interface
      subroutine rhs_iface(self, t, y, dydt)
         import :: ode_system_t, dp
         class(ode_system_t), intent(inout) :: self
         real(dp), intent(in) :: t
         complex(dp), intent(in) :: y(:)
         complex(dp), intent(out) :: dydt(:)
      end subroutine rhs_iface
   end interface

   !> integrator tolerances (scipy defaults)
   real(dp), public :: ode_rtol = 1.0e-3_dp
   real(dp), public :: ode_atol = 1.0e-6_dp

   real(dp), parameter :: c(6) = [0.0_dp, 1.0_dp/5, 3.0_dp/10, 4.0_dp/5, 8.0_dp/9, 1.0_dp]
   real(dp), parameter :: a2(1) = [1.0_dp/5]
   real(dp), parameter :: a3(2) = [3.0_dp/40, 9.0_dp/40]
   real(dp), parameter :: a4(3) = [44.0_dp/45, -56.0_dp/15, 32.0_dp/9]
   real(dp), parameter :: a5(4) = [19372.0_dp/6561, -25360.0_dp/2187, 64448.0_dp/6561, -212.0_dp/729]
   real(dp), parameter :: a6(5) = [9017.0_dp/3168, -355.0_dp/33, 46732.0_dp/5247, 49.0_dp/176, &
                                   -5103.0_dp/18656]
   real(dp), parameter :: b(6) = [35.0_dp/384, 0.0_dp, 500.0_dp/1113, 125.0_dp/192, -2187.0_dp/6784, &
                                  11.0_dp/84]
   real(dp), parameter :: e(7) = [-71.0_dp/57600, 0.0_dp, 71.0_dp/16695, -71.0_dp/1920, 17253.0_dp/339200, &
                                  -22.0_dp/525, 1.0_dp/40]
   !> Butcher tableau A (6 x 6, lower triangular) and weights B of the six stages
   real(dp), parameter :: rk45_a(6, 6) = reshape([ &
      0.0_dp, a2(1), a3(1), a4(1), a5(1), a6(1), &
      0.0_dp, 0.0_dp, a3(2), a4(2), a5(2), a6(2), &
      0.0_dp, 0.0_dp, 0.0_dp, a4(3), a5(3), a6(3), &
      0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, a5(4), a6(4), &
      0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, a6(5), &
      0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], [6, 6])
   real(dp), parameter :: rk45_b(6) = b
   integer, parameter :: error_estimator_order = 4
   real(dp), parameter :: safety = 0.9_dp, min_factor = 0.2_dp, max_factor = 10.0_dp

   public :: solve_rk45, rk45_a, rk45_b, solve_bdf, rk45_dense_eval

   !> continuous RK45 solution (scipy OdeSolution of RkDenseOutput pieces): step k covers
   !> [ts(k), ts(k+1)] with y = y_old(:, k) + h(k) Q(:, :, k) [x, x^2, x^3, x^4]
   type, public :: rk45_dense_t
      real(dp), allocatable :: ts(:), h(:)
      complex(dp), allocatable :: y_old(:, :), q(:, :, :)
      integer :: n_segments = 0
   end type rk45_dense_t

   !> dense-output matrix P of scipy's RK45
   real(dp), parameter :: rk45_p(7, 4) = reshape([ &
      1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
      -8048581381.0_dp/2820520608.0_dp, 0.0_dp, 131558114200.0_dp/32700410799.0_dp, &
      -1754552775.0_dp/470086768.0_dp, 127303824393.0_dp/49829197408.0_dp, -282668133.0_dp/205662961.0_dp, &
      40617522.0_dp/29380423.0_dp, &
      8663915743.0_dp/2820520608.0_dp, 0.0_dp, -68118460800.0_dp/10900136933.0_dp, &
      14199869525.0_dp/1410260304.0_dp, -318862633887.0_dp/49829197408.0_dp, 2019193451.0_dp/616988883.0_dp, &
      -110615467.0_dp/29380423.0_dp, &
      -12715105075.0_dp/11282082432.0_dp, 0.0_dp, 87487479700.0_dp/32700410799.0_dp, &
      -10690763975.0_dp/1880347072.0_dp, 701980252875.0_dp/199316789632.0_dp, -1453857185.0_dp/822651844.0_dp, &
      69997945.0_dp/29380423.0_dp], [7, 4])

   integer, parameter :: BDF_MAX_ORDER = 5, NEWTON_MAXITER = 4
   real(dp), parameter :: BDF_MIN_FACTOR = 0.2_dp, BDF_MAX_FACTOR = 10.0_dp

contains

   pure real(dp) function rms_norm(x)
      complex(dp), intent(in) :: x(:)
      rms_norm = sqrt(sum(abs(x)**2)/real(size(x), dp))
   end function rms_norm

   !> integrate from t0 to t1 starting at y; on return y holds y(t1).
   !> success is false if the step size underflows or the solution becomes non-finite.
   subroutine solve_rk45(sys, t0, t1, y, success, rtol, atol, nfev, nsteps, t_hist, y_hist, max_step, t_eval, y_eval, &
                         dense)
      class(ode_system_t), intent(inout) :: sys
      real(dp), intent(in) :: t0, t1
      complex(dp), intent(inout) :: y(:)
      logical, intent(out) :: success
      real(dp), intent(in), optional :: rtol, atol
      integer, intent(out), optional :: nfev, nsteps
      !> accepted time points (including t0) and states y_hist(:, k) at t_hist(k)
      real(dp), allocatable, intent(out), optional :: t_hist(:)
      complex(dp), allocatable, intent(out), optional :: y_hist(:, :)
      !> largest step (scipy max_step)
      real(dp), intent(in), optional :: max_step
      !> increasing times in [t0, t1] (t0 < t1) at which to sample the dense interpolant
      real(dp), intent(in), optional :: t_eval(:)
      complex(dp), allocatable, intent(out), optional :: y_eval(:, :)
      !> the dense solution over [t0, t1]
      type(rk45_dense_t), intent(out), optional :: dense
      complex(dp), dimension(size(y)) :: f, f1, y_new, f_new, scale_c
      real(dp), allocatable :: th(:)
      complex(dp), allocatable :: yh(:, :)
      complex(dp) :: k(size(y), 7)
      real(dp) :: rt, at, t, h_abs, h, t_new, direction, err_norm, factor, min_step, d0, d1, d2, h0, h1
      real(dp) :: interval, scale(size(y)), mstep, t_old
      complex(dp) :: qm(size(y), 4)
      logical :: accepted, rejected, need_q
      integer :: nf, ns, ie, i, j
      rt = ode_rtol; at = ode_atol
      mstep = huge(1.0_dp)
      if (present(max_step)) mstep = max_step
      need_q = present(t_eval) .or. present(dense)
      ie = 1
      if (present(t_eval)) then
         allocate (y_eval(size(y), size(t_eval)))
         if (size(t_eval) > 0) then
            if (t_eval(1) < min(t0, t1) .or. t_eval(size(t_eval)) > max(t0, t1) .or. t1 < t0) &
               error stop 'solve_rk45: t_eval must be increasing within [t0, t1]'
         end if
      end if
      if (present(dense)) then
         allocate (dense%ts(1), dense%h(0), dense%y_old(size(y), 0), dense%q(size(y), 4, 0))
         dense%ts(1) = t0
      end if
      if (present(rtol)) rt = rtol
      if (present(atol)) at = atol
      success = .true.
      nf = 0; ns = 0
      interval = abs(t1 - t0)
      if (present(t_hist)) then
         allocate (th(16), yh(size(y), 16))
         th(1) = t0; yh(:, 1) = y
      end if
      if (interval == 0.0_dp) then
         if (present(t_hist)) then
            t_hist = th(1:1); y_hist = yh(:, 1:1)
         end if
         if (present(nfev)) nfev = 0
         if (present(nsteps)) nsteps = 0
         return
      end if
      direction = sign(1.0_dp, t1 - t0)
      t = t0
      call sys%rhs(t, y, f); nf = nf + 1
      ! initial step (scipy.integrate._ivp.common.select_initial_step)
      scale = at + abs(y)*rt
      d0 = rms_norm(y/scale)
      d1 = rms_norm(f/scale)
      if (d0 < 1e-5_dp .or. d1 < 1e-5_dp) then
         h0 = 1e-6_dp
      else
         h0 = 0.01_dp*d0/d1
      end if
      h0 = min(h0, interval)
      call sys%rhs(t + h0*direction, y + h0*direction*f, f1); nf = nf + 1
      d2 = rms_norm((f1 - f)/scale)/h0
      if (d1 <= 1e-15_dp .and. d2 <= 1e-15_dp) then
         h1 = max(1e-6_dp, h0*1e-3_dp)
      else
         h1 = (0.01_dp/max(d1, d2))**(1.0_dp/(error_estimator_order + 1))
      end if
      h_abs = min(100.0_dp*h0, h1, interval, mstep)

      do while (direction*(t - t1) < 0.0_dp)
         min_step = 10.0_dp*abs(nearest(t, direction) - t)
         if (h_abs > mstep) then
            h_abs = mstep
         else if (h_abs < min_step) then
            h_abs = min_step
         end if
         accepted = .false.; rejected = .false.
         do while (.not. accepted)
            if (h_abs < min_step) then
               success = .false.
               exit
            end if
            h = h_abs*direction
            t_new = t + h
            if (direction*(t_new - t1) > 0.0_dp) t_new = t1
            h = t_new - t
            h_abs = abs(h)
            ! Dormand-Prince stages
            k(:, 1) = f
            call sys%rhs(t + c(2)*h, y + h*(k(:, 1)*a2(1)), k(:, 2))
            call sys%rhs(t + c(3)*h, y + h*(k(:, 1)*a3(1) + k(:, 2)*a3(2)), k(:, 3))
            call sys%rhs(t + c(4)*h, y + h*(k(:, 1)*a4(1) + k(:, 2)*a4(2) + k(:, 3)*a4(3)), k(:, 4))
            call sys%rhs(t + c(5)*h, y + h*(k(:, 1)*a5(1) + k(:, 2)*a5(2) + k(:, 3)*a5(3) + k(:, 4)*a5(4)), k(:, 5))
            call sys%rhs(t + c(6)*h, y + h*(k(:, 1)*a6(1) + k(:, 2)*a6(2) + k(:, 3)*a6(3) + k(:, 4)*a6(4) &
                                            + k(:, 5)*a6(5)), k(:, 6))
            y_new = y + h*(k(:, 1)*b(1) + k(:, 3)*b(3) + k(:, 4)*b(4) + k(:, 5)*b(5) + k(:, 6)*b(6))
            call sys%rhs(t + h, y_new, f_new)
            k(:, 7) = f_new
            nf = nf + 6
            scale = at + max(abs(y), abs(y_new))*rt
            scale_c = h*(k(:, 1)*e(1) + k(:, 3)*e(3) + k(:, 4)*e(4) + k(:, 5)*e(5) + k(:, 6)*e(6) + k(:, 7)*e(7))
            err_norm = rms_norm(scale_c/scale)
            if (err_norm /= err_norm) then  ! NaN: treat as rejection with minimal factor
               h_abs = h_abs*min_factor
               rejected = .true.
               cycle
            end if
            if (err_norm < 1.0_dp) then
               if (err_norm == 0.0_dp) then
                  factor = max_factor
               else
                  factor = min(max_factor, safety*err_norm**(-1.0_dp/(error_estimator_order + 1)))
               end if
               if (rejected) factor = min(1.0_dp, factor)
               h_abs = h_abs*factor
               accepted = .true.
            else
               h_abs = h_abs*max(min_factor, safety*err_norm**(-1.0_dp/(error_estimator_order + 1)))
               rejected = .true.
            end if
         end do
         if (.not. success) exit
         if (need_q) then
            do j = 1, 4
               do i = 1, size(y)
                  qm(i, j) = sum(k(i, :)*rk45_p(:, j))
               end do
            end do
         end if
         t_old = t
         if (present(t_eval)) then
            do while (ie <= size(t_eval))
               if (t_eval(ie) > t_new) exit
               y_eval(:, ie) = dense_value(y, qm, t_old, h, t_eval(ie))
               ie = ie + 1
            end do
         end if
         if (present(dense)) then
            dense%ts = [dense%ts, t_new]
            dense%h = [dense%h, h]
            dense%y_old = reshape([dense%y_old, y], [size(y), size(dense%h)])
            dense%q = reshape([dense%q, qm], [size(y), 4, size(dense%h)])
            dense%n_segments = size(dense%h)
         end if
         t = t_new
         y = y_new
         f = f_new
         ns = ns + 1
         if (present(t_hist)) then
            if (ns + 1 > size(th)) call grow(th, yh)
            th(ns + 1) = t; yh(:, ns + 1) = y
         end if
      end do
      if (present(t_hist)) then
         t_hist = th(1:ns + 1)
         y_hist = yh(:, 1:ns + 1)
      end if
      if (any(y /= y)) success = .false.
      if (present(nfev)) nfev = nf
      if (present(nsteps)) nsteps = ns
   end subroutine solve_rk45

   !> RkDenseOutput: y_old + h Q [x, x^2, x^3, x^4] with x = (t - t_old)/h
   pure function dense_value(y_old, qm, t_old, h, t) result(v)
      complex(dp), intent(in) :: y_old(:), qm(:, :)
      real(dp), intent(in) :: t_old, h, t
      complex(dp) :: v(size(y_old))
      real(dp) :: x, p(4)
      x = (t - t_old)/h
      p(1) = x
      p(2) = p(1)*x
      p(3) = p(2)*x
      p(4) = p(3)*x
      v = h*(qm(:, 1)*p(1) + qm(:, 2)*p(2) + qm(:, 3)*p(3) + qm(:, 4)*p(4)) + y_old
   end function dense_value

   !> evaluate the dense solution at t (scipy OdeSolution: segment searchsorted(ts, t, 'left') - 1,
   !> clipped to the existing segments; ascending integration only)
   function rk45_dense_eval(dense, t) result(v)
      type(rk45_dense_t), intent(in) :: dense
      real(dp), intent(in) :: t
      complex(dp) :: v(size(dense%y_old, 1))
      integer :: seg
      if (dense%n_segments == 0) error stop 'rk45_dense_eval: empty solution'
      seg = count(dense%ts < t)        ! searchsorted left, minus one, plus one for 1-based
      seg = min(max(seg, 1), dense%n_segments)
      v = dense_value(dense%y_old(:, seg), dense%q(:, :, seg), dense%ts(seg), dense%h(seg), t)
   end function rk45_dense_eval


   !> forward-difference Jacobian d f_i / d y_j (used when a system does not supply one)
   subroutine default_jacobian(self, t, y, jac)
      class(ode_system_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: jac(:, :)
      complex(dp) :: f0(size(y)), f1(size(y)), yh(size(y))
      real(dp) :: h
      integer :: j
      call self%rhs(t, y, f0)
      do j = 1, size(y)
         h = sqrt(epsilon(1.0_dp))*max(1.0_dp, abs(y(j)))
         yh = y
         yh(j) = yh(j) + h
         call self%rhs(t, yh, f1)
         jac(:, j) = (f1 - f0)/h
      end do
   end subroutine default_jacobian

   !> LU factors with partial pivoting on |re| + |im| (LAPACK zgetrf)
   subroutine lu_factor_c(a, piv)
      complex(dp), intent(inout) :: a(:, :)
      integer, intent(out) :: piv(:)
      complex(dp) :: tmp(size(a, 2))
      integer :: n, k, p, i
      n = size(a, 1)
      do k = 1, n
         p = k - 1 + maxloc(abs(real(a(k:n, k), dp)) + abs(aimag(a(k:n, k))), 1)
         piv(k) = p
         if (p /= k) then
            tmp = a(k, :)
            a(k, :) = a(p, :)
            a(p, :) = tmp
         end if
         if (a(k, k) /= (0.0_dp, 0.0_dp)) then
            do i = k + 1, n
               a(i, k) = a(i, k)/a(k, k)
               a(i, k + 1:n) = a(i, k + 1:n) - a(i, k)*a(k, k + 1:n)
            end do
         end if
      end do
   end subroutine lu_factor_c

   function lu_solve_c(a, piv, b) result(x)
      complex(dp), intent(in) :: a(:, :), b(:)
      integer, intent(in) :: piv(:)
      complex(dp) :: x(size(b)), t
      integer :: n, k
      n = size(b)
      x = b
      do k = 1, n
         if (piv(k) /= k) then
            t = x(k); x(k) = x(piv(k)); x(piv(k)) = t
         end if
      end do
      do k = 2, n
         x(k) = x(k) - sum(a(k, 1:k - 1)*x(1:k - 1))
      end do
      do k = n, 1, -1
         x(k) = (x(k) - sum(a(k, k + 1:n)*x(k + 1:n)))/a(k, k)
      end do
   end function lu_solve_c

   !> matrix R of compute_R (order + 1 square) for changing the difference array
   function compute_r(order, factor) result(r)
      integer, intent(in) :: order
      real(dp), intent(in) :: factor
      real(dp) :: r(0:order, 0:order)
      real(dp) :: m(0:order, 0:order)
      integer :: i, j
      m = 0.0_dp
      do i = 1, order
         do j = 1, order
            m(i, j) = (i - 1 - factor*j)/real(i, dp)
         end do
      end do
      m(0, :) = 1.0_dp
      r(0, :) = m(0, :)
      do i = 1, order
         r(i, :) = r(i - 1, :)*m(i, :)
      end do
   end function compute_r

   !> rescale the differences D(0:order, :) after a step-size change by factor
   subroutine change_d(d, order, factor)
      complex(dp), intent(inout) :: d(0:, :)
      integer, intent(in) :: order
      real(dp), intent(in) :: factor
      real(dp) :: ru(0:order, 0:order)
      ru = matmul(compute_r(order, factor), compute_r(order, 1.0_dp))
      d(0:order, :) = matmul(transpose(cmplx(ru, 0.0_dp, dp)), d(0:order, :))
   end subroutine change_d

   !> initial step of scipy's select_initial_step for an error estimator of the given order
   real(dp) function initial_step(sys, t0, y0, t_bound, f0, direction, order, rtol, atol) result(h)
      class(ode_system_t), intent(inout) :: sys
      real(dp), intent(in) :: t0, t_bound, direction, rtol, atol
      complex(dp), intent(in) :: y0(:), f0(:)
      integer, intent(in) :: order
      real(dp) :: scale(size(y0)), d0, d1, d2, h0, h1, interval
      complex(dp) :: y1(size(y0)), f1(size(y0))
      interval = abs(t_bound - t0)
      if (interval == 0.0_dp) then
         h = 0.0_dp
         return
      end if
      scale = atol + abs(y0)*rtol
      d0 = rms_norm(y0/scale)
      d1 = rms_norm(f0/scale)
      if (d0 < 1e-5_dp .or. d1 < 1e-5_dp) then
         h0 = 1e-6_dp
      else
         h0 = 0.01_dp*d0/d1
      end if
      h0 = min(h0, interval)
      y1 = y0 + h0*direction*f0
      call sys%rhs(t0 + h0*direction, y1, f1)
      d2 = rms_norm((f1 - f0)/scale)/h0
      if (d1 <= 1e-15_dp .and. d2 <= 1e-15_dp) then
         h1 = max(1e-6_dp, h0*1e-3_dp)
      else
         h1 = (0.01_dp/max(d1, d2))**(1.0_dp/(order + 1))
      end if
      h = min(100.0_dp*h0, h1, interval)
   end function initial_step

   !> integrate y' = f(t, y) from t0 to t1 by scipy's BDF method (defaults rtol 1e-3, atol 1e-6);
   !> success is false if the step size underflows or the solution becomes non-finite
   subroutine solve_bdf(sys, t0, t1, y, success, rtol, atol, nsteps)
      class(ode_system_t), intent(inout) :: sys
      real(dp), intent(in) :: t0, t1
      complex(dp), intent(inout) :: y(:)
      logical, intent(out) :: success
      real(dp), intent(in), optional :: rtol, atol
      integer, intent(out), optional :: nsteps
      real(dp), parameter :: kappa(0:5) = [0.0_dp, -0.1850_dp, -1.0_dp/9.0_dp, -0.0823_dp, -0.0415_dp, 0.0_dp]
      real(dp) :: gamma_(0:5), alpha(0:5), error_const(0:5), rt, at, direction, t, h_abs, h, t_new, newton_tol
      real(dp) :: min_step, c, safety_, error_norm, factor, error_m_norm, error_p_norm, factors(3), en(3)
      real(dp) :: scale(size(y))
      complex(dp) :: f(size(y)), y_predict(size(y)), psi(size(y)), y_new(size(y)), dd(size(y))
      complex(dp) :: jac(size(y), size(y)), lu(size(y), size(y))
      complex(dp), allocatable :: d(:, :)
      integer :: piv(size(y)), n, order, n_equal_steps, n_iter, i, k, ns, delta_order
      logical :: have_lu, converged, current_jac, accepted
      n = size(y)
      rt = 1.0e-3_dp; at = 1.0e-6_dp
      if (present(rtol)) rt = rtol
      if (present(atol)) at = atol
      rt = max(rt, 100.0_dp*epsilon(1.0_dp))
      success = .true.
      ns = 0
      if (present(nsteps)) nsteps = 0
      if (t1 == t0) return
      direction = sign(1.0_dp, t1 - t0)
      gamma_(0) = 0.0_dp
      do k = 1, 5
         gamma_(k) = gamma_(k - 1) + 1.0_dp/k
      end do
      alpha = (1.0_dp - kappa)*gamma_
      do k = 0, 5
         error_const(k) = kappa(k)*gamma_(k) + 1.0_dp/(k + 1)
      end do
      t = t0
      call sys%rhs(t, y, f)
      h_abs = initial_step(sys, t, y, t1, f, direction, 1, rt, at)
      newton_tol = max(10.0_dp*epsilon(1.0_dp)/rt, min(0.03_dp, sqrt(rt)))
      call sys%jacobian(t, y, jac)
      allocate (d(0:BDF_MAX_ORDER + 2, n))
      d = (0.0_dp, 0.0_dp)
      d(0, :) = y
      d(1, :) = f*h_abs*direction
      order = 1
      n_equal_steps = 0
      have_lu = .false.
      do while (direction*(t - t1) < 0.0_dp)
         min_step = 10.0_dp*abs(nearest(t, direction) - t)
         if (h_abs < min_step) then
            call change_d(d, order, min_step/h_abs)
            h_abs = min_step
            n_equal_steps = 0
         end if
         current_jac = .false.
         accepted = .false.
         do while (.not. accepted)
            if (h_abs < min_step) then
               success = .false.
               return
            end if
            h = h_abs*direction
            t_new = t + h
            if (direction*(t_new - t1) > 0.0_dp) then
               t_new = t1
               call change_d(d, order, abs(t_new - t)/h_abs)
               n_equal_steps = 0
               have_lu = .false.
            end if
            h = t_new - t
            h_abs = abs(h)
            y_predict = sum(d(0:order, :), dim=1)
            scale = at + rt*abs(y_predict)
            psi = matmul(gamma_(1:order), d(1:order, :))/alpha(order)
            converged = .false.
            c = h/alpha(order)
            do while (.not. converged)
               if (.not. have_lu) then
                  lu = -c*jac
                  do i = 1, n
                     lu(i, i) = lu(i, i) + 1.0_dp
                  end do
                  call lu_factor_c(lu, piv)
                  have_lu = .true.
               end if
               call newton(t_new, y_predict, c, psi, scale, converged, n_iter, y_new, dd)
               if (.not. converged) then
                  if (current_jac) exit
                  call sys%jacobian(t_new, y_predict, jac)
                  have_lu = .false.
                  current_jac = .true.
               end if
            end do
            if (.not. converged) then
               factor = 0.5_dp
               h_abs = h_abs*factor
               call change_d(d, order, factor)
               n_equal_steps = 0
               have_lu = .false.
               cycle
            end if
            safety_ = 0.9_dp*(2*NEWTON_MAXITER + 1)/real(2*NEWTON_MAXITER + n_iter, dp)
            scale = at + rt*abs(y_new)
            error_norm = rms_norm(error_const(order)*dd/scale)
            if (error_norm > 1.0_dp) then
               factor = max(BDF_MIN_FACTOR, safety_*error_norm**(-1.0_dp/(order + 1)))
               h_abs = h_abs*factor
               call change_d(d, order, factor)
               n_equal_steps = 0
            else
               accepted = .true.
            end if
         end do
         ns = ns + 1
         n_equal_steps = n_equal_steps + 1
         t = t_new
         y = y_new
         d(order + 2, :) = dd - d(order + 1, :)
         d(order + 1, :) = dd
         do i = order, 0, -1
            d(i, :) = d(i, :) + d(i + 1, :)
         end do
         if (any(y /= y)) then
            success = .false.
            return
         end if
         if (n_equal_steps < order + 1) cycle
         if (order > 1) then
            error_m_norm = rms_norm(error_const(order - 1)*d(order, :)/scale)
         else
            error_m_norm = huge(1.0_dp)
         end if
         if (order < BDF_MAX_ORDER) then
            error_p_norm = rms_norm(error_const(order + 1)*d(order + 2, :)/scale)
         else
            error_p_norm = huge(1.0_dp)
         end if
         en = [error_m_norm, error_norm, error_p_norm]
         do i = 1, 3
            if (en(i) == 0.0_dp) then
               factors(i) = huge(1.0_dp)
            else if (en(i) == huge(1.0_dp)) then
               factors(i) = 0.0_dp
            else
               factors(i) = en(i)**(-1.0_dp/(order + i - 1))
            end if
         end do
         delta_order = maxloc(factors, 1) - 2
         order = order + delta_order
         factor = min(BDF_MAX_FACTOR, safety_*maxval(factors))
         h_abs = h_abs*factor
         call change_d(d, order, factor)
         n_equal_steps = 0
         have_lu = .false.
      end do
      if (present(nsteps)) nsteps = ns
   contains
      !> simplified Newton iterations of solve_bdf_system
      subroutine newton(t_new, y_predict, c, psi, scale, converged, n_iter, yy, dsum)
         real(dp), intent(in) :: t_new, c, scale(:)
         complex(dp), intent(in) :: y_predict(:), psi(:)
         logical, intent(out) :: converged
         integer, intent(out) :: n_iter
         complex(dp), intent(out) :: yy(:), dsum(:)
         complex(dp) :: ff(size(yy)), dy(size(yy))
         real(dp) :: dy_norm, dy_norm_old, rate
         logical :: have_old
         integer :: kk
         dsum = (0.0_dp, 0.0_dp)
         yy = y_predict
         have_old = .false.
         converged = .false.
         dy_norm_old = 0.0_dp
         do kk = 0, NEWTON_MAXITER - 1
            n_iter = kk + 1
            call sys%rhs(t_new, yy, ff)
            if (any(ff /= ff) .or. any(abs(real(ff, dp)) > huge(1.0_dp)) .or. any(abs(aimag(ff)) > huge(1.0_dp))) exit
            dy = lu_solve_c(lu, piv, c*ff - psi - dsum)
            dy_norm = rms_norm(dy/scale)
            if (have_old) then
               rate = dy_norm/dy_norm_old
               if (rate >= 1.0_dp .or. rate**(NEWTON_MAXITER - kk)/(1.0_dp - rate)*dy_norm > newton_tol) exit
            end if
            yy = yy + dy
            dsum = dsum + dy
            if (dy_norm == 0.0_dp) then
               converged = .true.
               exit
            end if
            if (have_old) then
               if (rate/(1.0_dp - rate)*dy_norm < newton_tol) then
                  converged = .true.
                  exit
               end if
            end if
            dy_norm_old = dy_norm
            have_old = .true.
         end do
      end subroutine newton
   end subroutine solve_bdf

   subroutine grow(th, yh)
      real(dp), allocatable, intent(inout) :: th(:)
      complex(dp), allocatable, intent(inout) :: yh(:, :)
      real(dp), allocatable :: t2(:)
      complex(dp), allocatable :: y2(:, :)
      allocate (t2(2*size(th)), y2(size(yh, 1), 2*size(th)))
      t2(1:size(th)) = th
      y2(:, 1:size(th)) = yh
      call move_alloc(t2, th)
      call move_alloc(y2, yh)
   end subroutine grow

end module svm_ode
