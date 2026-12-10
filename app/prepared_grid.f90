!> Prepared Fourier grid for the LogSV model: sigma0 scenarios, the sigma0 sensitivity and
!> forward delta and gamma from saved expansion coefficients, checked against central
!> differences of freshly prepared grids (LogSVPricer.prepare_fourier).
program prepared_grid
   use stochvolmodels
   implicit none
   type(logsv_params_t) :: params
   type(option_chain_t) :: chain, up, dn
   type(prepared_fourier_grid_t) :: grid, risk
   type(vec_t), allocatable :: prices(:), scen(:), vegas(:), deltas(:), gammas(:), p_up(:), p_dn(:)
   type(fourier_settings_t) :: fs
   logical :: ok
   character(len=:), allocatable :: msg
   real(dp), parameter :: h = 1e-3_dp
   integer :: i, j

   params = logsv_params(sigma0=1.0_dp, theta=1.0_dp, kappa1=5.0_dp, kappa2=5.0_dp, beta=0.2_dp, volvol=2.0_dp)
   chain = get_uniform_chain([0.25_dp, 0.5_dp], [1.0_dp], [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])

   call logsv_prepare_fourier(chain, params, grid, ok, msg)
   call stop_on_failure('preparation')
   write (*, '(a,i0,a,i0,a)') 'prepared grid: ', grid%plan%n_nodes(), ' nodes, ', grid%diagnostics%evaluations, &
      ' coefficient evaluations'
   call grid%price_chain(chain, prices, ok, msg)
   call stop_on_failure('pricing')
   call grid%price_chain(chain, scen, ok, msg, state=1.1_dp)
   call stop_on_failure('sigma0 scenario')

   ! certify the risk integrals, then query them with no further coefficient solves
   call grid%refined_for(chain, risk, ok, msg, sensitivity_atol=1e-7_dp, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
   call stop_on_failure('refinement')
   write (*, '(a,i0,a,i0,a)') 'risk grid:     ', risk%plan%n_nodes(), ' nodes, ', risk%diagnostics%evaluations, &
      ' coefficient evaluations'
   call risk%state_sensitivity(chain, vegas, ok, msg, atol=1e-7_dp)
   call stop_on_failure('sigma0 sensitivity')
   call risk%forward_greeks(chain, deltas, gammas, ok, msg, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
   call stop_on_failure('forward greeks')

   ! central differences: sigma0 on the risk grid, forwards on freshly prepared grids
   call risk%price_chain(chain, p_up, ok, msg, state=params%sigma0 + h)
   call stop_on_failure('sigma0 bump')
   call risk%price_chain(chain, p_dn, ok, msg, state=params%sigma0 - h)
   call stop_on_failure('sigma0 bump')
   up = chain; dn = chain
   up%forwards = chain%forwards + h; dn%forwards = chain%forwards - h
   fs%price_atol = 1e-10_dp

   write (*, '(/,a)') '  ttm  strike type    price   sigma0=1.1    dP/dsigma0  (central diff)      delta     gamma'
   do i = 1, size(chain%ttms)
      do j = 1, size(chain%strikes_ttms(i)%v)
         write (*, '(f5.2,f8.2,a5,2f11.6,2f13.6,2f10.5)') chain%ttms(i), chain%strikes_ttms(i)%v(j), &
            trim(chain%optiontypes_ttms(i)%v(j)), prices(i)%v(j), scen(i)%v(j), vegas(i)%v(j), &
            (p_up(i)%v(j) - p_dn(i)%v(j))/(2.0_dp*h), deltas(i)%v(j), gammas(i)%v(j)
      end do
   end do

   ! forward delta and gamma against differences of repricing at bumped forwards
   block
      type(vec_t), allocatable :: f_up(:), f_dn(:), f_0(:)
      real(dp) :: err_d, err_g
      call fresh(up, f_up)
      call fresh(dn, f_dn)
      call fresh(chain, f_0)
      err_d = 0.0_dp; err_g = 0.0_dp
      do i = 1, size(chain%ttms)
         err_d = max(err_d, maxval(abs((f_up(i)%v - f_dn(i)%v)/(2.0_dp*h) - deltas(i)%v)))
         err_g = max(err_g, maxval(abs((f_up(i)%v - 2.0_dp*f_0(i)%v + f_dn(i)%v)/h**2 - gammas(i)%v)))
      end do
      write (*, '(/,a,es9.2,a,es9.2)') 'max |delta - central difference| = ', err_d, &
         ',  max |gamma - second difference| = ', err_g
   end block

contains

   subroutine stop_on_failure(what)
      character(len=*), intent(in) :: what
      if (.not. ok) then
         write (*, '(a)') what//' failed: '//msg
         error stop 1
      end if
   end subroutine stop_on_failure

   !> premiums of the chain on its own tightly checked grid
   subroutine fresh(c, p)
      type(option_chain_t), intent(in) :: c
      type(vec_t), allocatable, intent(out) :: p(:)
      type(prepared_fourier_grid_t) :: g
      call logsv_prepare_fourier(c, params, g, ok, msg, fourier=fs)
      call stop_on_failure('bumped preparation')
      call g%price_chain(c, p, ok, msg)
      call stop_on_failure('bumped pricing')
   end subroutine fresh

end program prepared_grid
