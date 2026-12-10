!> Forward sensitivities of the classical LogSV log-return transform for calibration.
!>
!> PARAMS4 fixes both mean-reversion rates; PARAMS5 fits kappa1 with kappa2 = kappa1/theta.
!> The coefficient tangents are propagated on the accepted RK45 steps of the pricing
!> solve by differentiating each Runge-Kutta stage (discrete forward mode). Tensor
!> derivatives along each free direction are exact central differences, because every
!> entry of M, L, H is at most quadratic along a straight line in parameter space.
!>
!> Translates stochvolmodels/models/logsv/_calibration_sensitivities.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_sensitivities
   use svm_kinds, only: dp, is_finite
   use svm_ode, only: solve_rk45, rk45_a, rk45_b
   use svm_logsv_params, only: logsv_params_t
   use svm_logsv_affine, only: affine_ode_t, func_a_ode_quadratic_terms, EXPANSION_SECOND
   implicit none
   private
   public :: calibration_transform_jacobian

   integer, parameter :: n = 5

contains

   !> log M and dM/d(sigma0, theta, [kappa1], beta, volvol) at each expiry and node:
   !> logs(n_ttm, n_phi) and ders(n_ttm, n_phi, n_columns), n_columns = 4 (PARAMS4) or 5
   subroutine calibration_transform_jacobian(params, ttms, phi, fit_kappa1, logs, ders, ok, msg)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttms(:)
      complex(dp), intent(in) :: phi(:)
      logical, intent(in) :: fit_kappa1
      complex(dp), allocatable, intent(out) :: logs(:, :), ders(:, :, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp) :: point(5), upper(5, 4), lower(5, 4), widths(4), steps(4), dirs(4, 5), y
      integer :: free(4), nt, j, col, i
      complex(dp) :: basis(n), basis_prime(n - 1)
      real(dp), allocatable :: intervals(:)
      logical :: oks
      ok = .true.
      msg = ''
      if (params%has_backbone()) error stop 'calibration coefficient sensitivities require the fixed unit backbone'
      ! stencil in primitive coordinates (theta, kappa1, kappa2, beta, volvol)
      point = [params%theta, params%kappa1, params%kappa2, params%beta, params%volvol]
      if (fit_kappa1) then
         nt = 4
         free = [1, 2, 4, 5]
      else
         nt = 3
         free(1:3) = [1, 4, 5]
      end if
      dirs = 0.0_dp
      do j = 1, nt
         dirs(j, free(j)) = 1.0_dp
      end do
      if (fit_kappa1) then   ! on kappa2 = kappa1/theta both free coordinates move kappa2
         dirs(1, 3) = -params%kappa2/params%theta
         dirs(2, 3) = 1.0_dp/params%theta
      end if
      do j = 1, nt
         steps(j) = 0.125_dp*max(1.0_dp, abs(point(free(j))))
         upper(:, j) = point + steps(j)*dirs(j, :)
         lower(:, j) = point - steps(j)*dirs(j, :)
         widths(j) = 2.0_dp*steps(j)
      end do
      y = params%sigma0 - params%theta
      do i = 1, n
         basis(i) = cmplx(y**(i - 1), 0.0_dp, dp)
      end do
      do i = 1, n - 1
         basis_prime(i) = i*basis(i)
      end do
      intervals = ttms - [0.0_dp, ttms(:size(ttms) - 1)]
      allocate (logs(size(ttms), size(phi)), ders(size(ttms), size(phi), nt + 1))
      ! nodes are independent; build with -fopenmp to differentiate them in parallel
      !$omp parallel do private(oks) reduction(.and.:ok) schedule(dynamic, 8)
      do col = 1, size(phi)
         call node_jacobian(phi(col), point, upper, lower, widths, nt, intervals, basis, basis_prime, &
                            logs(:, col), ders(:, col, :), oks)
         ok = ok .and. oks
      end do
      !$omp end parallel do
      if (.not. ok) msg = 'LogSV coefficient integration failed or derivative is nonfinite in the calibration Jacobian'
   end subroutine calibration_transform_jacobian

   !> transform and its parameter derivatives at one node for all expiries
   subroutine node_jacobian(ph, point, upper, lower, widths, nt, intervals, basis, basis_prime, logs, ders, ok)
      complex(dp), intent(in) :: ph
      real(dp), intent(in) :: point(5), upper(:, :), lower(:, :), widths(:)
      integer, intent(in) :: nt
      real(dp), intent(in) :: intervals(:)
      complex(dp), intent(in) :: basis(n), basis_prime(n - 1)
      complex(dp), intent(out) :: logs(:), ders(:, :)
      logical, intent(out) :: ok
      complex(dp), allocatable :: m(:, :, :), l(:, :), h(:), mp(:, :, :), lp(:, :), hp(:), mm(:, :, :), ll(:, :), hh(:)
      complex(dp) :: dm(nt, n, n, n), dl(nt, n, n), dh(nt, n), a(n), slopes(nt, n), initial_vol, row(nt + 1)
      real(dp), allocatable :: t_hist(:)
      complex(dp), allocatable :: y_hist(:, :)
      type(affine_ode_t) :: sys
      integer :: i, j
      ok = .true.
      call assemble(point, ph, m, l, h)
      do j = 1, nt
         call assemble(upper(:, j), ph, mp, lp, hp)
         call assemble(lower(:, j), ph, mm, ll, hh)
         dm(j, :, :, :) = (mp - mm)/widths(j)
         dl(j, :, :) = (lp - ll)/widths(j)
         dh(j, :) = (hp - hh)/widths(j)
      end do
      sys%n = n
      sys%m = m; sys%l = l; sys%h = h
      a = (0.0_dp, 0.0_dp)
      slopes = (0.0_dp, 0.0_dp)
      do i = 1, size(intervals)
         call solve_rk45(sys, 0.0_dp, intervals(i), a, ok, t_hist=t_hist, y_hist=y_hist)
         if (.not. ok) return
         call propagate(t_hist, y_hist, slopes, m, l, h, dm, dl, dh)
         logs(i) = sum(a*basis)
         initial_vol = sum(a(2:)*basis_prime)
         row(1) = initial_vol
         do j = 1, nt
            row(j + 1) = sum(slopes(j, :)*basis)
         end do
         row(2) = row(2) - initial_vol   ! theta also moves the expansion centre
         row = row*exp(logs(i))
         if (.not. all(is_finite(real(row))) .or. .not. all(is_finite(aimag(row)))) then
            ok = .false.
            return
         end if
         ders(i, :) = row
      end do
   end subroutine node_jacobian

   subroutine assemble(pt, ph, m_, l_, h_)
      real(dp), intent(in) :: pt(5)
      complex(dp), intent(in) :: ph
      complex(dp), allocatable, intent(out) :: m_(:, :, :), l_(:, :), h_(:)
      call func_a_ode_quadratic_terms(pt(1), pt(2), pt(3), pt(4), pt(5), ph, (0.0_dp, 0.0_dp), .true., &
                                      EXPANSION_SECOND, 1.0_dp, m_, l_, h_)
   end subroutine assemble

   !> F and F_A S + F_p for all tangent columns at one stage; state(1, :) is A
   pure subroutine stage(state, rhs, m, l, h, dm, dl, dh)
      complex(dp), intent(in) :: state(:, :), m(:, :, :), l(:, :), h(:), dm(:, :, :, :), dl(:, :, :), dh(:, :)
      complex(dp), intent(out) :: rhs(:, :)
      complex(dp) :: ma, jac
      integer :: k, ii, jj, nt
      nt = size(dh, 1)
      do k = 1, n
         rhs(1, k) = h(k)
         do jj = 1, nt
            rhs(jj + 1, k) = dh(jj, k)
         end do
         do ii = 1, n
            ma = sum(m(k, ii, :)*state(1, :))
            rhs(1, k) = rhs(1, k) + state(1, ii)*(ma + l(k, ii))
            jac = 2.0_dp*ma + l(k, ii)
            do jj = 1, nt
               rhs(jj + 1, k) = rhs(jj + 1, k) + jac*state(jj + 1, ii) + &
                                state(1, ii)*(sum(dm(jj, k, ii, :)*state(1, :)) + dl(jj, k, ii))
            end do
         end do
      end do
   end subroutine stage

   !> replay the accepted RK45 steps and differentiate the coefficient flow
   pure subroutine propagate(times, primal, sl, m, l, h, dm, dl, dh)
      real(dp), intent(in) :: times(:)
      complex(dp), intent(in) :: primal(:, :)   ! (n, n_times)
      complex(dp), intent(inout) :: sl(:, :)    ! (nt, n)
      complex(dp), intent(in) :: m(:, :, :), l(:, :), h(:), dm(:, :, :, :), dl(:, :, :), dh(:, :)
      complex(dp) :: start(size(sl, 1) + 1, n), st(size(sl, 1) + 1, n), stages(6, size(sl, 1) + 1, n)
      real(dp) :: dt
      integer :: t, s, e
      start(2:, :) = sl
      do t = 1, size(times) - 1
         dt = times(t + 1) - times(t)
         start(1, :) = primal(:, t)
         do s = 1, 6
            st = start
            do e = 1, s - 1
               st = st + (dt*rk45_a(s, e))*stages(e, :, :)
            end do
            call stage(st, stages(s, :, :), m, l, h, dm, dl, dh)
         end do
         do s = 1, 6
            start(2:, :) = start(2:, :) + (dt*rk45_b(s))*stages(s, 2:, :)
         end do
      end do
      sl = start(2:, :)
   end subroutine propagate

end module svm_logsv_sensitivities
