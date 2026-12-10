!> Compare fstochvolmodels with reference values written by the Python package
!> (tools/gen_reference.py) into test/reference/python_{core,controlled,calib}.txt.
!> A missing file or key is reported as SKIP.
program test_python_reference
   use stochvolmodels
   implicit none
   integer :: n_fail = 0, n_pass = 0, n_skip = 0
   character(len=*), parameter :: files(3) = [character(len=40) :: 'test/reference/python_core.txt', &
                                              'test/reference/python_controlled.txt', 'test/reference/python_calib.txt']
   type(option_chain_t) :: btc, uni, qchain

   btc = get_btc_test_chain_data()
   uni = get_uniform_chain([1.0_dp/52.0_dp, 0.25_dp, 1.0_dp, 2.0_dp], [1.0_dp], &
                           [0.6_dp, 0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.25_dp, 1.6_dp])
   qchain = new_option_chain([0.25_dp, 1.0_dp], [1.0_dp, 1.0_dp], [vec_t([0.08_dp, 0.12_dp, 0.16_dp, 0.25_dp]), &
                             vec_t([0.08_dp, 0.12_dp, 0.16_dp, 0.25_dp])], &
                             [cvec_t(['C ', 'C ', 'C ', 'C ']), cvec_t(['C ', 'C ', 'C ', 'C '])])

   call core_cases()
   call controlled_cases()
   call calib_cases()

   write (*, '(/,a,i0,a,i0,a,i0)') 'reference tests passed: ', n_pass, ', failed: ', n_fail, ', skipped: ', n_skip
   if (n_fail > 0) error stop 1

contains

   !> look up key in the reference files
   subroutine get_ref(key, vals, found)
      character(len=*), intent(in) :: key
      real(dp), allocatable, intent(out) :: vals(:)
      logical, intent(out) :: found
      character(len=200000) :: line
      character(len=200) :: k
      integer :: u, ios, n, f, ip
      found = .false.
      do f = 1, size(files)
         open (newunit=u, file=trim(files(f)), status='old', action='read', iostat=ios)
         if (ios /= 0) cycle
         do
            read (u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            ip = index(line, ' ')
            k = line(:ip - 1)
            if (trim(k) /= key) cycle
            read (line(ip:), *) n
            allocate (vals(n))
            read (line(ip:), *) n, vals
            found = .true.
            exit
         end do
         close (u)
         if (found) return
      end do
   end subroutine get_ref

   !> pass if |got - ref| <= atol + rtol |ref| elementwise
   subroutine compare(key, got, rtol, atol)
      character(len=*), intent(in) :: key
      real(dp), intent(in) :: got(:), rtol, atol
      real(dp), allocatable :: ref(:)
      logical :: found
      real(dp) :: worst
      call get_ref(key, ref, found)
      if (.not. found) then
         n_skip = n_skip + 1
         write (*, '(a,a)') 'SKIP ', key
         return
      end if
      if (size(ref) /= size(got)) then
         n_fail = n_fail + 1
         write (*, '(a,a,a,i0,a,i0)') 'FAIL ', key, ': size ', size(got), ' vs ', size(ref)
         return
      end if
      worst = maxval(abs(got - ref)/(atol + rtol*abs(ref)))
      if (worst <= 1.0_dp .and. all(is_finite(got))) then
         n_pass = n_pass + 1
         write (*, '(a,a,t52,a,es9.2,a,es9.2)') 'PASS ', key, 'max abs diff', maxval(abs(got - ref)), &
            '  max rel diff', maxval(abs(got - ref)/max(abs(ref), tiny(1.0_dp)))
      else
         n_fail = n_fail + 1
         write (*, '(a,a,t52,a,es9.2,a,f0.2)') 'FAIL ', key, 'max abs diff', maxval(abs(got - ref)), &
            '  tolerance multiple ', worst
      end if
   end subroutine compare

   function logsv_sets(name) result(p)
      character(len=*), intent(in) :: name
      type(logsv_params_t) :: p
      select case (name)
      case ('qs')
         p = logsv_params(1.0_dp, 1.0_dp, 5.0_dp, 5.0_dp, 0.2_dp, 2.0_dp)
      case ('base')
         p = logsv_params(0.40_dp, 0.34_dp, 2.0_dp, 3.0_dp, -0.40_dp, 0.65_dp)
      case ('alt')
         p = logsv_params(0.28_dp, 0.40_dp, 2.0_dp, 3.0_dp, -0.65_dp, 0.85_dp)
      case ('btc')
         p = LOGSV_BTC_PARAMS()
      end select
   end function logsv_sets

   function heston_sets(name) result(p)
      character(len=*), intent(in) :: name
      type(heston_params_t) :: p
      select case (name)
      case ('h1')
         p = heston_params(0.04_dp, 0.04_dp, 2.0_dp, -0.7_dp, 0.3_dp)
      case ('h2')
         p = heston_params(0.04_dp, 0.04_dp, 0.5_dp, -0.9_dp, 1.0_dp)
      case ('hbtc')
         p = BTC_HESTON_PARAMS()
      end select
   end function heston_sets

   function backbone_params() result(p)
      type(logsv_params_t) :: p
      p = logsv_sets('base')
      call p%set_vol_backbone([0.1_dp, 0.5_dp, 2.0_dp], [1.1_dp, 0.9_dp, 1.0_dp])
   end function backbone_params

   subroutine core_cases()
      character(len=4) :: names(4) = ['qs  ', 'base', 'alt ', 'btc ']
      character(len=4) :: hnames(3) = ['h1  ', 'h2  ', 'hbtc']
      character(len=:), allocatable :: nm
      type(logsv_params_t) :: p
      type(vec_t), allocatable :: pr(:), se(:)
      type(random_block_t), allocatable :: blocks(:)
      type(heston_paths_t) :: hpaths
      integer :: i
      real(dp), parameter :: rt = 1e-8_dp
      do i = 1, 4
         nm = trim(names(i))
         p = logsv_sets(nm)
         call compare('logsv_price_'//nm//'_uni_spot_second', flatten(logsv_chain_pricer(p, uni)), rt, 1e-12_dp)
         call compare('logsv_price_'//nm//'_uni_spot_first', &
                      flatten(logsv_chain_pricer(p, uni, expansion_order=EXPANSION_FIRST)), rt, 1e-12_dp)
         call compare('logsv_price_'//nm//'_uni_inv_second', &
                      flatten(logsv_chain_pricer(p, uni, is_spot_measure=.false.)), rt, 1e-12_dp)
         call compare('logsv_price_'//nm//'_btc_spot_second', flatten(logsv_chain_pricer(p, btc)), rt, 1e-8_dp)
         call compare('logsv_price_'//nm//'_btc_inv_second', &
                      flatten(logsv_chain_pricer(p, btc, is_spot_measure=.false.)), rt, 1e-8_dp)
         call compare('logsv_ivol_'//nm//'_btc', flatten(logsv_compute_model_ivols_for_chain(btc, p)), rt, 1e-10_dp)
      end do
      call compare('logsv_qvar_base', flatten(logsv_chain_pricer(logsv_sets('base'), qchain, variable_type=VAR_Q_VAR)), &
                   rt, 1e-12_dp)
      call compare('logsv_qvar_alt', flatten(logsv_chain_pricer(logsv_sets('alt'), qchain, variable_type=VAR_Q_VAR)), &
                   rt, 1e-12_dp)
      p = logsv_sets('base')
      call compare('pdf_x_base', logsv_pdfs(p, 1.0_dp, linspace(-1.5_dp, 1.0_dp, 26)), rt, 1e-12_dp)
      call compare('pdf_sigma_base', logsv_pdfs(p, 1.0_dp, linspace(0.05_dp, 1.0_dp, 20), variable_type=VAR_SIGMA), &
                   rt, 1e-12_dp)
      call compare('pdf_qvar_base', logsv_pdfs(p, 1.0_dp, linspace(0.02_dp, 0.4_dp, 20), variable_type=VAR_Q_VAR), &
                   rt, 1e-12_dp)
      call compare('logsv_price_backbone_uni', flatten(logsv_chain_pricer(backbone_params(), uni)), rt, 1e-12_dp)
      call compare('logsv_price_backbone_hist_uni', &
                   flatten(logsv_chain_pricer(backbone_params(), uni, historical_backbone_order=.true.)), rt, 1e-12_dp)
      do i = 1, 3
         nm = trim(hnames(i))
         call compare('heston_price_'//nm//'_uni', flatten(heston_price_chain(uni, heston_sets(nm))), 1e-10_dp, 1e-13_dp)
         call compare('heston_price_'//nm//'_btc', flatten(heston_price_chain(btc, heston_sets(nm))), 1e-10_dp, 1e-9_dp)
      end do
      call compare('heston_qvar_h1', flatten(heston_chain_pricer(heston_sets('h1'), qchain, variable_type=VAR_Q_VAR)), &
                   1e-10_dp, 1e-13_dp)
      blocks = get_randoms_for_chain_valuation(btc%ttms, 2000, 360, 10)
      call logsv_mc_chain_pricer_fixed_randoms(btc, logsv_sets('btc'), blocks, pr, se)
      call compare('logsv_mcfixed_btc_btc', flatten(pr), 1e-10_dp, 1e-9_dp)
      call compare('logsv_mcfixed_std_btc_btc', flatten(se), 1e-10_dp, 1e-9_dp)
      call logsv_mc_chain_pricer_fixed_randoms(btc, logsv_sets('base'), blocks, pr, se)
      call compare('logsv_mcfixed_base_btc', flatten(pr), 1e-10_dp, 1e-9_dp)
      call compare('logsv_mcfixed_std_base_btc', flatten(se), 1e-10_dp, 1e-9_dp)
      hpaths = heston_simulate_paths(heston_sets('h1'), [0.0_dp, 0.25_dp, 1.0_dp], 1.0_dp, 1000, 52, 5, 'euler')
      call compare('heston_paths_euler', [hpaths%log_returns(1:5, 3), hpaths%variance(1:5, 3), &
                   hpaths%quadratic_variance(1:5, 3), mean(hpaths%log_returns(:, 3))], 1e-10_dp, 1e-13_dp)
      hpaths = heston_simulate_paths(heston_sets('h1'), [0.0_dp, 0.25_dp, 1.0_dp], 1.0_dp, 1000, 52, 5, 'qe_m')
      call compare('heston_paths_qe_m', [hpaths%log_returns(1:5, 3), hpaths%variance(1:5, 3), &
                   hpaths%quadratic_variance(1:5, 3), mean(hpaths%log_returns(:, 3))], 1e-10_dp, 1e-13_dp)
   end subroutine core_cases

   subroutine controlled_cases()
      character(len=4) :: names(4) = ['qs  ', 'base', 'alt ', 'btc ']
      character(len=4) :: hnames(3) = ['h1  ', 'h2  ', 'hbtc']
      character(len=:), allocatable :: nm, cn, msg
      type(logsv_params_t) :: p
      type(fourier_settings_t) :: fs, tight
      type(logsv_transform_t) :: tr
      type(fourier_plan_t) :: plan
      type(quadrature_diagnostics_t) :: diag
      type(vec_t), allocatable :: pr(:)
      type(option_chain_t) :: chain
      complex(dp), allocatable :: logs(:, :), ders(:, :, :)
      real(dp), allocatable :: re(:), im(:)
      logical :: ok
      integer :: i, c, a, b, k
      real(dp), parameter :: rt = 1e-8_dp
      tight%price_atol = 1e-9_dp
      do i = 1, 4
         nm = trim(names(i))
         p = logsv_sets(nm)
         do c = 1, 2
            if (c == 1) then
               chain = uni; cn = 'uni'
            else
               chain = btc; cn = 'btc'
            end if
            call compare('cf_logsv_price_'//nm//'_'//cn, flatten(logsv_chain_pricer(p, chain, fourier=fs)), rt, &
                         merge(1e-12_dp, 1e-8_dp, c == 1))
            tr%params = p
            tr%ttms = chain%ttms
            call integrate_vanilla_chain(tr, chain%ttms, chain%forwards, chain%discfactors, chain%strikes_ttms, &
                                         chain%optiontypes_ttms, .true., [fs], plan, pr, diag, ok, msg)
            call compare('cf_logsv_edges_'//nm//'_'//cn, plan%edges, 1e-14_dp, 0.0_dp)
            call compare('cf_logsv_evals_'//nm//'_'//cn, [real(diag%evaluations, dp), real(diag%refinements, dp)], &
                         0.0_dp, 0.5_dp)
         end do
         call compare('cf_logsv_price_'//nm//'_uni_inv', &
                      flatten(logsv_chain_pricer(p, uni, is_spot_measure=.false., fourier=fs)), rt, 1e-12_dp)
         call compare('cf_logsv_price_'//nm//'_uni_tight', flatten(logsv_chain_pricer(p, uni, fourier=tight)), &
                      rt, 1e-13_dp)
      end do
      call compare('cf_logsv_price_backbone_uni', flatten(logsv_chain_pricer(backbone_params(), uni, fourier=fs)), &
                   rt, 1e-12_dp)
      do i = 1, 3
         nm = trim(hnames(i))
         call compare('cf_heston_price_'//nm//'_uni', flatten(heston_price_chain(uni, heston_sets(nm), fs)), &
                      1e-10_dp, 1e-12_dp)
         call compare('cf_heston_price_'//nm//'_btc', flatten(heston_price_chain(btc, heston_sets(nm), fs)), &
                      1e-10_dp, 1e-8_dp)
      end do
      do k = 1, 2
         call calibration_transform_jacobian(LOGSV_BTC_PARAMS(), btc%ttms, &
                                             -0.5_dp + iu*[0.0_dp, 0.7_dp, 3.0_dp, 11.0_dp], k == 2, logs, ders, ok, msg)
         ! Python ravels (ttm, phi[, column]) row-major
         re = [((real(logs(a, b)), b=1, size(logs, 2)), a=1, size(logs, 1))]
         im = [((aimag(logs(a, b)), b=1, size(logs, 2)), a=1, size(logs, 1))]
         call compare('cf_jac_logs_'//merge('p5', 'p4', k == 2), [re, im], 1e-9_dp, 1e-12_dp)
         re = [(((real(ders(a, b, c)), c=1, size(ders, 3)), b=1, size(ders, 2)), a=1, size(ders, 1))]
         im = [(((aimag(ders(a, b, c)), c=1, size(ders, 3)), b=1, size(ders, 2)), a=1, size(ders, 1))]
         call compare('cf_jac_ders_'//merge('p5', 'p4', k == 2), [re, im], 1e-8_dp, 1e-12_dp)
      end do
   end subroutine controlled_cases

   subroutine calib_cases()
      type(logsv_params_t) :: start, fit
      type(heston_params_t) :: hfit
      type(fourier_settings_t) :: fs
      start = logsv_params(sigma0=1.2_dp, theta=0.6_dp, kappa1=2.21_dp, kappa2=2.18_dp, beta=-0.5_dp, volvol=1.0_dp)
      if (.not. has_key('calib_logsv_params4_mma') .and. .not. has_key('calib_cf_logsv_params4_mma')) then
         call compare('calib_cf_logsv_params4_mma', [0.0_dp], 0.0_dp, 0.0_dp)
         call compare('calib_logsv_params4_mma', [0.0_dp], 0.0_dp, 0.0_dp)
         call compare('calib_cf_heston_btc', [0.0_dp], 0.0_dp, 0.0_dp)
         call compare('calib_heston_btc', [0.0_dp], 0.0_dp, 0.0_dp)
         return
      end if
      fit = logsv_calibrate_model_params_to_chain(btc, start, model_calibration_type=LOGSV_PARAMS4, &
                                                  constraints_type=CONSTRAINT_MMA_MARTINGALE, fourier=fs)
      call compare('calib_cf_logsv_params4_mma', [fit%sigma0, fit%theta, fit%kappa1, fit%kappa2, fit%beta, &
                   fit%volvol], 1e-4_dp, 1e-6_dp)
      fit = logsv_calibrate_model_params_to_chain(btc, start, model_calibration_type=LOGSV_PARAMS4, &
                                                  constraints_type=CONSTRAINT_MMA_MARTINGALE)
      call compare('calib_logsv_params4_mma', [fit%sigma0, fit%theta, fit%kappa1, fit%kappa2, fit%beta, fit%volvol], &
                   1e-4_dp, 1e-6_dp)
      hfit = heston_calibrate_model_params_to_chain(btc, BTC_HESTON_PARAMS(), fourier=fs)
      ! The Heston BTC optimum lies on the Feller boundary in a valley that is flat in kappa:
      ! fits 1e-3 apart in kappa differ by 1e-11 relative in the objective, below SLSQP's
      ! ftol = 1e-8, so parameters are compared at 5e-4 relative.
      call compare('calib_cf_heston_btc', [hfit%v0, hfit%theta, hfit%kappa, hfit%rho, hfit%volvol], 5e-4_dp, 1e-6_dp)
      hfit = heston_calibrate_model_params_to_chain(btc, BTC_HESTON_PARAMS())
      call compare('calib_heston_btc', [hfit%v0, hfit%theta, hfit%kappa, hfit%rho, hfit%volvol], 5e-4_dp, 1e-6_dp)
   end subroutine calib_cases

   logical function has_key(key)
      character(len=*), intent(in) :: key
      real(dp), allocatable :: v(:)
      call get_ref(key, v, has_key)
   end function has_key

end program test_python_reference
