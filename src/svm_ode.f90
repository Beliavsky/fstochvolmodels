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
module svm_ode
   use svm_kinds, only: dp
   implicit none
   private

   !> right-hand side of y' = f(t, y)
   type, abstract, public :: ode_system_t
   contains
      procedure(rhs_iface), deferred :: rhs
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

   public :: solve_rk45, rk45_a, rk45_b

contains

   pure real(dp) function rms_norm(x)
      complex(dp), intent(in) :: x(:)
      rms_norm = sqrt(sum(abs(x)**2)/real(size(x), dp))
   end function rms_norm

   !> integrate from t0 to t1 starting at y; on return y holds y(t1).
   !> success is false if the step size underflows or the solution becomes non-finite.
   subroutine solve_rk45(sys, t0, t1, y, success, rtol, atol, nfev, nsteps, t_hist, y_hist)
      class(ode_system_t), intent(inout) :: sys
      real(dp), intent(in) :: t0, t1
      complex(dp), intent(inout) :: y(:)
      logical, intent(out) :: success
      real(dp), intent(in), optional :: rtol, atol
      integer, intent(out), optional :: nfev, nsteps
      !> accepted time points (including t0) and states y_hist(:, k) at t_hist(k)
      real(dp), allocatable, intent(out), optional :: t_hist(:)
      complex(dp), allocatable, intent(out), optional :: y_hist(:, :)
      complex(dp), dimension(size(y)) :: f, f1, y_new, f_new, scale_c
      real(dp), allocatable :: th(:)
      complex(dp), allocatable :: yh(:, :)
      complex(dp) :: k(size(y), 7)
      real(dp) :: rt, at, t, h_abs, h, t_new, direction, err_norm, factor, min_step, d0, d1, d2, h0, h1
      real(dp) :: interval, scale(size(y))
      logical :: accepted, rejected
      integer :: nf, ns
      rt = ode_rtol; at = ode_atol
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
      h_abs = min(100.0_dp*h0, h1, interval)

      do while (direction*(t - t1) < 0.0_dp)
         min_step = 10.0_dp*abs(nearest(t, direction) - t)
         if (h_abs < min_step) h_abs = min_step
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
