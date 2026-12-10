!> Fit classical LogSV to the bundled Bitcoin IVs and simulate the fitted risk-neutral paths
!> (translation of examples/getting_started/calibrate_and_simulate_logsv.py). As in the
!> Python example the fit uses controlled Fourier quadrature (fourier={}) with analytic
!> gradients; run with the argument "legacy" for the historical uniform-grid objective.
program calibrate_btc_logsv
   use stochvolmodels
   implicit none
   type(option_chain_t) :: chain
   type(logsv_params_t) :: start, fitted
   type(logsv_paths_t) :: paths
   type(vec_t), allocatable :: mids(:), ivols(:)
   real(dp) :: rmse
   integer(8) :: t0, t1, rate
   integer :: i, j, n, istat
   type(fourier_settings_t) :: fourier
   character(len=16) :: arg
   call get_command_argument(1, arg)

   chain = get_btc_test_chain_data()
   start = logsv_params(sigma0=1.2_dp, theta=0.6_dp, kappa1=2.21_dp, kappa2=2.18_dp, beta=-0.5_dp, volvol=1.0_dp)
   call system_clock(t0, rate)
   if (trim(arg) == 'legacy') then
      fitted = logsv_calibrate_model_params_to_chain(chain, start, model_calibration_type=LOGSV_PARAMS4, &
                                                     constraints_type=CONSTRAINT_MMA_MARTINGALE, verbose=.true., &
                                                     istat=istat)
   else
      fitted = logsv_calibrate_model_params_to_chain(chain, start, model_calibration_type=LOGSV_PARAMS4, &
                                                     constraints_type=CONSTRAINT_MMA_MARTINGALE, verbose=.true., &
                                                     istat=istat, fourier=fourier)
   end if
   call system_clock(t1)
   write (*, '(a,f0.2,a)') 'calibration time ', real(t1 - t0, dp)/rate, ' s'
   write (*, '(a,a)') 'fitted: ', fitted%to_str()

   ! fit quality
   mids = chain%get_mid_vols()
   ivols = chain%compute_model_ivols_from_chain_data(logsv_chain_pricer(fitted, chain, fourier=fourier))
   write (*, '(/,a)') ' slice     strike type   market    model   bid-ask/2'
   rmse = 0.0_dp; n = 0
   do i = 1, chain%n_slices()
      do j = 1, size(chain%strikes_ttms(i)%v)
         write (*, '(a6,f11.0,3x,a2,3f9.4)') trim(chain%ids(i)), chain%strikes_ttms(i)%v(j), &
            chain%optiontypes_ttms(i)%v(j), mids(i)%v(j), ivols(i)%v(j), &
            0.5_dp*(chain%ask_ivs(i)%v(j) - chain%bid_ivs(i)%v(j))
         rmse = rmse + (ivols(i)%v(j) - mids(i)%v(j))**2
         n = n + 1
      end do
   end do
   write (*, '(a,f0.5)') 'IV RMSE = ', sqrt(rmse/n)

   ! simulate the fitted dynamics at the four expiries
   paths = logsv_simulate_paths(fitted, [0.0_dp, chain%ttms], spot0=1.0_dp, n_paths=4096, steps_per_year=360, &
                                seed=17, is_spot_measure=.true.)
   write (*, '(/,i0,a,*(f8.4))') size(paths%assets, 1), ' paths at times in years ', paths%observation_times
   write (*, '(a,i0)') 'failed paths = ', paths%failed_path_count
   write (*, '(a,f0.4,a,f0.4)') 'Mean terminal normalized level=', sum(paths%assets(:, 5))/4096, &
      ', mean terminal annualized volatility=', sum(paths%sigma(:, 5))/4096
end program calibrate_btc_logsv
