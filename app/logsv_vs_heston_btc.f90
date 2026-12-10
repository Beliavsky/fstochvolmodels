!> Price the BTC chain with the published LogSV and Heston BTC parameters, compare the
!> Fourier implied vols with Monte Carlo under the money-market measure and, for LogSV,
!> with the inverse (coin) measure, then calibrate Heston to the same chain.
!> Mirrors plot_model_ivols_vs_mc and the Heston calibration of the Python pricers.
program logsv_vs_heston_btc
   use stochvolmodels
   implicit none
   type(option_chain_t) :: chain
   type(logsv_params_t) :: lp
   type(heston_params_t) :: hp, hfit
   type(vec_t), allocatable :: mids(:), lv(:), lv_inv(:), lmc(:), lse(:), lmcv(:), hv(:), hmc(:), hse(:), hmcv(:), hfv(:)
   integer :: i, j

   chain = get_btc_test_chain_data()
   mids = chain%get_mid_vols()
   lp = LOGSV_BTC_PARAMS()
   hp = BTC_HESTON_PARAMS()
   write (*, '(a,a)') 'LogSV:  ', lp%to_str()
   write (*, '(a,a)') 'Heston: ', hp%to_str()

   lv = logsv_compute_model_ivols_for_chain(chain, lp)
   lv_inv = chain%compute_model_ivols_from_chain_data(logsv_chain_pricer(lp, chain, is_spot_measure=.false.))
   call set_seed(1)
   call logsv_model_mc_price_chain(chain, lp, lmc, lse, nb_path=100000)
   lmcv = chain%compute_model_ivols_from_chain_data(lmc)

   hv = heston_compute_model_ivols_for_chain(chain, hp)
   call heston_mc_chain_pricer(chain, hp, hmc, hse, nb_path=100000)
   hmcv = chain%compute_model_ivols_from_chain_data(hmc)

   write (*, '(/,a)') ' slice    strike  market | LogSV  inverse     MC | Heston     MC'
   do i = 1, chain%n_slices()
      do j = 1, size(chain%strikes_ttms(i)%v)
         write (*, '(a5,f10.0,f8.4,a,3f7.4,a,2f7.4)') trim(chain%ids(i)), chain%strikes_ttms(i)%v(j), mids(i)%v(j), &
            ' |', lv(i)%v(j), lv_inv(i)%v(j), lmcv(i)%v(j), ' |', hv(i)%v(j), hmcv(i)%v(j)
      end do
   end do

   write (*, '(/,a)') 'calibrating Heston to the BTC chain (Feller constraint)'
   hfit = heston_calibrate_model_params_to_chain(chain, hp, verbose=.true.)
   write (*, '(a,a)') 'fitted Heston: ', hfit%to_str()
   hfv = heston_compute_model_ivols_for_chain(chain, hfit)
   write (*, '(a,f0.5)') 'Heston IV RMSE = ', sqrt(sum((flatten(hfv) - flatten(mids))**2)/chain%n_quotes())
   write (*, '(a,f0.5)') 'LogSV (published BTC params) IV RMSE = ', &
      sqrt(sum((flatten(lv) - flatten(mids))**2)/chain%n_quotes())
end program logsv_vs_heston_btc
