!> Deterministic offline first result for the LogSV pricer
!> (translation of examples/getting_started/quickstart.py).
program quickstart
   use stochvolmodels
   implicit none
   type(logsv_params_t) :: params
   type(option_chain_t) :: chain
   type(vec_t), allocatable :: prices(:), ivols(:)
   real(dp) :: price, ivol, sd
   integer(8) :: t0, t1, rate
   integer :: i, j
   call system_clock(t0, rate)
   params = logsv_params(sigma0=1.0_dp, theta=1.0_dp, kappa1=5.0_dp, kappa2=5.0_dp, beta=0.2_dp, volvol=2.0_dp)

   call logsv_price_vanilla(params, ttm=0.25_dp, forward=1.0_dp, strike=1.0_dp, optiontype='C', &
                            price=price, ivol=ivol)

   chain = get_uniform_chain(ttms=[0.25_dp, 0.5_dp], forwards=[1.0_dp, 1.0_dp], &
                             strikes=[0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp], ids=['3m', '6m'])
   prices = logsv_price_chain(chain, params)
   ivols = chain%compute_model_ivols_from_chain_data(prices)

   write (*, '(a,f10.6,a)') 'vanilla_price      = ', price, '   (Python: 0.197698)'
   write (*, '(a,f10.6,a)') 'vanilla_ivol       = ', ivol, '   (Python: 1.001478)'
   write (*, '(a,f10.6,a)') 'six_month_atm_price= ', prices(2)%v(3), '   (Python: 0.275623)'
   write (*, '(a,f10.6,a)') 'six_month_atm_ivol = ', ivols(2)%v(3), '   (Python: 0.997347)'
   ! independent price / IV consistency check: ATM call = 2 N(sigma sqrt(T)/2) - 1
   write (*, '(a,es10.2)') 'ATM price-IV consistency error = ', &
      abs(price - (2.0_dp*ncdf_exact(ivol*sqrt(0.25_dp)/2.0_dp) - 1.0_dp))
   write (*, '(/,a)') '  ttm    strike type     price      ivol'
   do i = 1, chain%n_slices()
      do j = 1, size(chain%strikes_ttms(i)%v)
         sd = ivols(i)%v(j)
         write (*, '(f6.2,f9.3,3x,a2,2f10.6)') chain%ttms(i), chain%strikes_ttms(i)%v(j), &
            chain%optiontypes_ttms(i)%v(j), prices(i)%v(j), sd
      end do
   end do
   call system_clock(t1)
   write (*, '(/,a,f0.2)') 'elapsed_seconds = ', real(t1 - t0, dp)/rate
end program quickstart
