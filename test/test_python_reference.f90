!> Compare fstochvolmodels with reference values written by the Python package
!> (tools/gen_reference.py) into test/reference/python_{core,controlled,calib,prepared,pde,jumps,lsv,terminal,hawkes,regime,discrete,products,solvers,fitters,rough,rates,rate_chains,estimation}.txt.
!> A missing file or key is reported as SKIP.
module reference_providers
   use stochvolmodels
   implicit none
   !> time-dependent 1-D coefficients of the pde reference section (TimeVaryingProvider1D)
   type, extends(coefficient_provider_1d_t) :: time_varying_provider_t
   contains
      procedure :: evaluate => tv_evaluate
   end type time_varying_provider_t
   !> generator of the explicit diffusion map in the Strang split reference case
   type(operator1d_t) :: strang_operator
contains
   function strang_diffusion(values, direction, step_size) result(r)
      real(dp), intent(in) :: values(:), step_size
      integer, intent(in) :: direction
      real(dp) :: r(size(values))
      type(tridiag_t) :: g
      g = strang_operator%generator(direction)
      r = values + step_size*g%apply(values)
   end function strang_diffusion

   subroutine tv_evaluate(self, time, grid, coefficients)
      class(time_varying_provider_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(grid1d_t), intent(in) :: grid
      type(pde1d_coefficients_t), intent(out) :: coefficients
      real(dp), allocatable :: vol(:)
      vol = 0.2_dp + 0.1_dp*time + 0.05_dp*tanh(grid%nodes)
      coefficients%variance = 0.5_dp*vol*vol
      coefficients%drift = 0.03_dp - coefficients%variance
      allocate (coefficients%discount(grid%size()))
      coefficients%discount = 0.02_dp + 0.01_dp*time
   end subroutine tv_evaluate
end module reference_providers

program test_python_reference
   use stochvolmodels
   use reference_providers
   implicit none
   integer :: n_fail = 0, n_pass = 0, n_skip = 0
   character(len=*), parameter :: files(18) = [character(len=40) :: 'test/reference/python_core.txt', &
                                              'test/reference/python_controlled.txt', 'test/reference/python_calib.txt', &
                                              'test/reference/python_prepared.txt', 'test/reference/python_pde.txt', &
                                              'test/reference/python_jumps.txt', 'test/reference/python_lsv.txt', &
                                              'test/reference/python_terminal.txt', 'test/reference/python_hawkes.txt', &
                                              'test/reference/python_regime.txt', 'test/reference/python_discrete.txt', &
                                              'test/reference/python_products.txt', 'test/reference/python_solvers.txt', &
                                              'test/reference/python_fitters.txt', 'test/reference/python_rough.txt', &
                                              'test/reference/python_rates.txt', 'test/reference/python_rate_chains.txt', &
                                              'test/reference/python_estimation.txt']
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
   call prepared_cases()
   call pde_cases()
   call jump_cases()
   call lsv_cases()
   call terminal_cases()
   call hawkes_cases()
   call regime_cases()
   call discrete_cases()
   call products_cases()
   call solver_cases()
   call fitter_cases()
   call rough_cases()
   call rates_cases()
   call rate_chain_cases()
   call estimation_cases()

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

   !> compare a prepared-grid result, or check that Python's check failed too
   subroutine check(key, ok, msg, got, rtol, atol)
      character(len=*), intent(in) :: key, msg
      logical, intent(in) :: ok
      type(vec_t), intent(in), optional :: got(:)
      real(dp), intent(in) :: rtol, atol
      if (ok) then
         if (has_key(key//'_fail')) then
            n_fail = n_fail + 1
            write (*, '(a,a,a)') 'FAIL ', key, ': Python check failed, Fortran passed'
         else
            call compare(key, flatten(got), rtol, atol)
         end if
      else if (has_key(key)) then
         n_fail = n_fail + 1
         write (*, '(a,a,a,a)') 'FAIL ', key, ': Fortran check failed: ', msg
      else
         call compare(key//'_fail', [1.0_dp], 0.0_dp, 0.5_dp)
      end if
   end subroutine check

   subroutine check_grid(key, g)
      character(len=*), intent(in) :: key
      type(prepared_fourier_grid_t), intent(in) :: g
      call compare(key//'_edges', g%plan%edges, 1e-14_dp, 0.0_dp)
      call compare(key//'_evals', [real(g%diagnostics%evaluations, dp), real(g%diagnostics%refinements, dp)], &
                   0.0_dp, 0.5_dp)
   end subroutine check_grid

   subroutine prepared_cases()
      character(len=2), parameter :: types(5) = ['P ', 'P ', 'C ', 'C ', 'C ']
      type(option_chain_t) :: seed, new, inv
      type(prepared_fourier_grid_t) :: grid, risk, tight, aligned
      type(fourier_overrides_t) :: fs_tight, fs_9, fs_rtol
      type(fourier_settings_t) :: fs_aligned
      type(vec_t), allocatable :: v(:), d(:), gm(:)
      character(len=:), allocatable :: msg, tag
      logical :: ok
      real(dp) :: scale, other, patol
      integer :: c
      if (.not. has_key('ph_prep_edges')) then
         call compare('ph_prep_edges', [0.0_dp], 0.0_dp, 0.0_dp)
         return
      end if
      fs_tight%price_atol = 1e-12_dp
      fs_9%price_atol = 1e-9_dp
      fs_rtol%price_rtol = 0.0_dp
      fs_aligned%price_atol_quotes = [vec_t(spread(1e-7_dp, 1, 5)), vec_t(spread(1e-7_dp, 1, 5))]
      do c = 1, 2
         if (c == 1) then
            tag = 'ph'; scale = 100.0_dp; other = 0.06_dp
         else
            tag = 'pl'; scale = 1.0_dp; other = 0.35_dp
         end if
         patol = 1e-9_dp*scale
         seed = new_option_chain([0.25_dp, 1.0_dp], [1.0_dp, 1.0_dp]*scale, &
                                 [vec_t([0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp]*scale), &
                                  vec_t([0.7_dp, 0.85_dp, 1.0_dp, 1.15_dp, 1.4_dp]*scale)], &
                                 [cvec_t(types), cvec_t(types)], discfactors=[0.99_dp, 0.96_dp])
         new = slice_to_chain(1.0_dp, 1.03_dp*scale, [0.6_dp, 0.95_dp, 1.03_dp, 1.5_dp, 2.0_dp]*scale, types, 0.95_dp)
         call prepare(tag, seed, grid)
         call check_grid(tag//'_prep', grid)
         call grid%price_chain(seed, v, ok, msg)
         call check(tag//'_price_seed', ok, msg, v, 1e-9_dp, patol)
         call grid%price_chain(seed, v, ok, msg, state=other)
         call check(tag//'_price_state', ok, msg, v, 1e-9_dp, patol)
         call grid%state_sensitivity(seed, v, ok, msg)
         call check(tag//'_sens_seed', ok, msg, v, 1e-9_dp, patol)
         call grid%forward_greeks(seed, d, gm, ok, msg)
         if (ok) v = [d, gm]
         call check(tag//'_greeks_seed', ok, msg, v, 1e-9_dp, 1e-9_dp)
         call grid%price_chain(new, v, ok, msg)
         call check(tag//'_price_new', ok, msg, v, 1e-9_dp, patol)
         call grid%price_chain(seed, v, ok, msg, fourier=fs_tight)
         call check(tag//'_price_tight', ok, msg, v, 1e-9_dp, patol)
         call grid%refined_for(new, risk, ok, msg, sensitivity_atol=1e-7_dp, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
         if (.not. ok) write (*, '(a)') 'refined_for failed: '//msg
         call check_grid(tag//'_risk', risk)
         call risk%price_chain(new, v, ok, msg)
         call check(tag//'_risk_price_new', ok, msg, v, 1e-9_dp, patol)
         call risk%state_sensitivity(new, v, ok, msg, atol=1e-7_dp)
         call check(tag//'_risk_sens_new', ok, msg, v, 1e-9_dp, patol)
         call risk%forward_greeks(new, d, gm, ok, msg, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
         if (ok) v = [d, gm]
         call check(tag//'_risk_greeks_new', ok, msg, v, 1e-9_dp, 1e-9_dp)
         call risk%price_chain(seed, v, ok, msg)
         call check(tag//'_risk_price_seed', ok, msg, v, 1e-9_dp, patol)
         call grid%refined_for(seed, tight, ok, msg, state=other, fourier=fs_9)
         if (.not. ok) write (*, '(a)') 'refined_for failed: '//msg
         call check_grid(tag//'_tight', tight)
         call tight%price_chain(seed, v, ok, msg, state=other, fourier=fs_9)
         call check(tag//'_tight_price', ok, msg, v, 1e-9_dp, 1e-3_dp*patol)
         call prepare(tag, seed, aligned, fs_aligned)
         call check_grid(tag//'_aligned', aligned)
         call aligned%price_chain(seed, v, ok, msg)
         call check(tag//'_aligned_price_seed', ok, msg, v, 1e-9_dp, patol)
         call aligned%price_chain(seed, v, ok, msg, fourier=fs_rtol)
         call check(tag//'_aligned_merge', ok, msg, v, 1e-9_dp, patol)
         call aligned%price_chain(new, v, ok, msg, fourier=fs_rtol)
         call check(tag//'_aligned_merge_new', ok, msg, v, 1e-9_dp, patol)
      end do
      inv = slice_to_chain(0.5_dp, 1.0_dp, [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp, 1.3_dp], &
                           ['IP', 'IP', 'IC', 'C ', 'P ', 'IC'], 0.98_dp)
      call logsv_prepare_fourier(inv, logsv_sets('alt'), grid, ok, msg, is_spot_measure=.false.)
      call check_grid('pl_inv', grid)
      call grid%price_chain(inv, v, ok, msg)
      call check('pl_inv_price', ok, msg, v, 1e-9_dp, 1e-9_dp)
      call grid%forward_greeks(inv, d, gm, ok, msg, delta_atol=1e-4_dp, gamma_atol=1e-4_dp)
      if (ok) v = [d, gm]
      call check('pl_inv_greeks', ok, msg, v, 1e-9_dp, 1e-9_dp)
   end subroutine prepared_cases

   subroutine prepare(tag, chain, g, fs)
      character(len=*), intent(in) :: tag
      type(option_chain_t), intent(in) :: chain
      type(prepared_fourier_grid_t), intent(out) :: g
      type(fourier_settings_t), intent(in), optional :: fs
      character(len=:), allocatable :: msg
      logical :: ok
      if (tag == 'ph') then
         call heston_prepare_fourier(chain, heston_sets('h1'), g, ok, msg, fs)
      else
         call logsv_prepare_fourier(chain, logsv_sets('alt'), g, ok, msg, fs)
      end if
      if (.not. ok) write (*, '(a)') 'preparation failed: '//msg
   end subroutine prepare

   !> C-order flattening of an (nx, ny) array, as numpy ravel
   function c_order(v) result(f)
      real(dp), intent(in) :: v(:, :)
      real(dp) :: f(size(v))
      f = reshape(transpose(v), [size(v)])
   end function c_order

   subroutine compare_scaled(key, got, rtol)
      character(len=*), intent(in) :: key
      real(dp), intent(in) :: got(:), rtol
      call compare(key, got, rtol, rtol*max(maxval(abs(got)), 1e-300_dp))
   end subroutine compare_scaled

   subroutine pde_cases()
      type(grid1d_t) :: g, ax
      type(tensor_grid2d_t) :: g2
      type(pde1d_solver_t) :: s1
      type(pde2d_adi_solver_t) :: s2
      type(static_provider_1d_t) :: p1
      type(static_provider_2d_t) :: p2
      type(time_varying_provider_t) :: tv
      type(pde_solution_1d_t) :: sol
      type(pde_solution_2d_t) :: sol2
      type(boundary_set_2d_t) :: natural, bounds
      type(pde_diagnostics_2d_t) :: d2
      type(logsv_pde_pricer_t) :: lp
      type(logsv_pde_result_t) :: lr
      type(local_vol_pde_pricer_t) :: vp
      type(local_vol_pde_result_t) :: vr
      type(local_vol_surface_t) :: surface
      type(option_chain_t) :: chain
      real(dp), allocatable :: payoff(:), xm(:, :), ym(:, :), payoff2(:, :), dg(:)
      character(len=*), parameter :: schemes(3) = [character(len=20) :: 'douglas', 'craig_sneyd', 'hundsdorfer_verwer']
      integer :: k, renorm
      if (.not. has_key('pde1_heat_values')) then
         call compare('pde1_heat_values', [0.0_dp], 0.0_dp, 0.0_dp)
         return
      end if
      ! 1-D forward heat equation
      g = grid1d_uniform(-1.0_dp, 1.0_dp, 101)
      p1%coefficients = pde1d_constant_coefficients(101, 0.02_dp, 0.0_dp, 0.0_dp)
      p1%is_time_dependent = .false.
      sol = s1%solve(g, p1, pair_natural(), PDE_FORWARD, linspace(0.0_dp, 0.25_dp, 65), g%project_delta(0.0_dp), &
                     save_times=[0.125_dp])
      call compare_scaled('pde1_heat_values', sol%values, 1e-10_dp)
      call compare_scaled('pde1_heat_saved', sol%saved_values(:, 1), 1e-10_dp)
      call check_diag1('pde1_heat_diag', sol%diagnostics(size(sol%diagnostics)))
      ! 1-D backward Black call, Dirichlet
      g = grid1d_concentrated(-2.0_dp, 2.0_dp, 201, 0.0_dp, 0.15_dp)
      payoff = max(exp(g%nodes) - 1.0_dp, 0.0_dp)
      p1%coefficients = pde1d_constant_coefficients(201, 0.02_dp, -0.02_dp, 0.0_dp)
      s1%config%theta = 0.5_dp
      sol = s1%solve(g, p1, pair_dirichlet(0.0_dp, payoff(201)), PDE_BACKWARD, linspace(0.0_dp, 0.5_dp, 129), payoff)
      call compare_scaled('pde1_black_values', sol%values, 1e-10_dp)
      ! time-dependent coefficients, linear extrapolation
      s1%config%coefficient_evaluation = EVAL_STEP_START
      sol = s1%solve(g, tv, pair_linear_extrapolation(), PDE_BACKWARD, linspace(0.0_dp, 1.0_dp, 41), payoff)
      call compare_scaled('pde1_linear_values', sol%values, 1e-10_dp)
      call check_diag1('pde1_linear_diag', sol%diagnostics(size(sol%diagnostics)))
      ! forward with discount and a strong drift
      g = grid1d_concentrated(-1.5_dp, 1.5_dp, 61, 0.1_dp, 0.3_dp)
      p1%coefficients%variance = spread(0.001_dp, 1, 61)
      p1%coefficients%drift = 2.0_dp*sin(3.0_dp*g%nodes)
      p1%coefficients%discount = spread(0.05_dp, 1, 61)
      s1 = pde1d_solver_t()
      s1%config%theta = 0.7_dp
      do renorm = 0, 1
         s1%density_policy%renormalize = renorm == 1
         sol = s1%solve(g, p1, pair_natural(), PDE_FORWARD, linspace(0.0_dp, 0.3_dp, 31), g%project_delta(0.1_dp))
         call compare_scaled('pde1_drift_values_'//achar(48 + renorm), sol%values, 1e-10_dp)
         call check_diag1('pde1_drift_diag_'//achar(48 + renorm), sol%diagnostics(size(sol%diagnostics)))
      end do

      ! 2-D forward Gaussian with covariance
      g2 = new_tensor_grid2d(grid1d_uniform(-1.0_dp, 1.0_dp, 41), grid1d_uniform(-1.0_dp, 1.0_dp, 31))
      p2%coefficients = pde2d_constant_coefficients(41, 31, 0.02_dp, 0.01_dp, 0.045_dp, -0.02_dp, -0.03_dp, 0.0_dp)
      p2%is_time_dependent = .false.
      natural%x = pair_natural(); natural%y = pair_natural()
      do k = 1, 3
         s2 = pde2d_adi_solver_t()
         s2%config%scheme = k
         sol2 = s2%solve(g2, p2, natural, PDE_FORWARD, 0.1_dp*linspace(0.0_dp, 1.0_dp, 17)**2, &
                         g2%project_delta(0.0_dp, 0.0_dp))
         d2 = sol2%diagnostics(size(sol2%diagnostics))
         call compare_scaled('pde2_fwd_'//trim(schemes(k)), c_order(sol2%values), 1e-10_dp)
         call compare('pde2_fwd_diag_'//trim(schemes(k)), [d2%mass, d2%mean_x, d2%mean_y, d2%variance_x, &
                      d2%variance_y, d2%covariance_xy, d2%x_left_boundary_rate], 1e-9_dp, 1e-14_dp)
      end do
      ! 2-D with discount on a nonuniform grid, forward and backward
      g2 = new_tensor_grid2d(grid1d_concentrated(-1.0_dp, 1.2_dp, 37, 0.0_dp, 0.3_dp), &
                             grid1d_concentrated(0.0_dp, 2.0_dp, 29, 0.5_dp, 0.4_dp))
      xm = g2%x_mesh(); ym = g2%y_mesh()
      p2%coefficients = pde2d_coefficients_t(0.5_dp*ym**2*0.3_dp, -0.5_dp*ym**2*0.3_dp + 0.01_dp, &
                                             0.2_dp*ym**2 + 0.01_dp, 1.5_dp*(0.5_dp - ym), -0.2_dp*ym**2*0.5_dp, &
                                             0.03_dp + 0.01_dp*xm**2)
      call finalize_coefficients_2d(p2%coefficients)
      payoff2 = max(exp(xm) - 1.0_dp, 0.0_dp)*(1.0_dp + 0.1_dp*ym)
      bounds%x = boundary_pair_t(dirichlet_boundary(0.0_dp), linear_extrapolation_boundary())
      bounds%y = pair_linear_extrapolation()
      do k = 1, 3
         s2 = pde2d_adi_solver_t()
         s2%config%scheme = k
         s2%config%theta = 0.6_dp
         sol2 = s2%solve(g2, p2, natural, PDE_FORWARD, linspace(0.0_dp, 0.5_dp, 21), g2%project_delta(0.1_dp, 0.5_dp))
         d2 = sol2%diagnostics(size(sol2%diagnostics))
         call compare_scaled('pde2_disc_'//trim(schemes(k)), c_order(sol2%values), 1e-10_dp)
         call compare('pde2_disc_diag_'//trim(schemes(k)), [d2%mass, d2%expected_mass, d2%negative_mass, &
                      real(d2%one_sided_x_nodes, dp), real(d2%one_sided_y_nodes, dp)], 1e-9_dp, 1e-12_dp)
         sol2 = s2%solve(g2, p2, bounds, PDE_BACKWARD, linspace(0.0_dp, 0.5_dp, 21), payoff2)
         call compare_scaled('pde2_back_'//trim(schemes(k)), c_order(sol2%values), 1e-10_dp)
      end do

      ! LogSV forward-density pricer: one week on a supplied grid
      chain = new_option_chain([7.0_dp/365.0_dp], [100.0_dp], [vec_t([95.0_dp, 100.0_dp, 105.0_dp])], &
                               [cvec_t(['P ', 'C ', 'C '])], discfactors=[0.98_dp])
      lp%grid = new_tensor_grid2d(grid1d_concentrated(-0.8_dp, 0.8_dp, 121, 0.0_dp, 0.2_dp*sqrt(7.0_dp/365.0_dp)), &
                                  grid1d_concentrated(0.0_dp, 0.8_dp, 61, 0.2_dp, 0.05_dp))
      lp%has_grid = .true.
      lp%steps_per_interval = [64]
      lr = lp%price_chain_detailed(chain, logsv_params(0.2_dp, 0.2_dp, 2.0_dp, 2.0_dp, -0.5_dp, 0.7_dp))
      call compare('pde_logsv_week', lr%prices(1)%v, 1e-9_dp, 1e-10_dp)
      call compare('pde_logsv_week_diag', [lr%expiries(1)%mass, lr%expiries(1)%normalized_forward, &
                   lr%expiries(1)%negative_mass, lr%expiries(1)%max_parity_error, &
                   lr%boundary_mass(1)%absolute_total, lr%peak_negative_mass()], 1e-6_dp, 1e-14_dp)
      ! default grid, two expiries
      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 102.0_dp], [vec_t([85.0_dp, 100.0_dp, 115.0_dp]), &
                               vec_t([70.0_dp, 100.0_dp, 140.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.99_dp, 0.96_dp])
      lp = logsv_pde_pricer_t()
      lp%steps_per_interval = [48, 32]
      g2 = logsv_pde_default_grid(logsv_params(0.4_dp, 0.35_dp, 2.0_dp, 3.0_dp, -0.4_dp, 0.9_dp), chain)
      call compare('pde_logsv_grid', [g2%x%nodes, g2%y%nodes], 1e-13_dp, 1e-15_dp)
      lr = lp%price_chain_detailed(chain, logsv_params(0.4_dp, 0.35_dp, 2.0_dp, 3.0_dp, -0.4_dp, 0.9_dp))
      call compare('pde_logsv_chain', flatten(lr%prices), 1e-9_dp, 1e-10_dp)
      call compare('pde_logsv_chain_iv', flatten(lr%implied_vols), 1e-8_dp, 1e-10_dp)
      call compare('pde_logsv_chain_diag', [lr%expiries(1)%mass, lr%expiries(1)%normalized_forward, &
                   lr%expiries(1)%negative_mass, lr%expiries(1)%max_parity_error, lr%expiries(2)%mass, &
                   lr%expiries(2)%normalized_forward, lr%expiries(2)%negative_mass, lr%expiries(2)%max_parity_error], &
                   1e-6_dp, 1e-14_dp)

      ! local volatility
      ax = grid1d_uniform(-0.5_dp, 0.5_dp, 5)
      surface = new_local_vol_surface([0.25_dp, 1.0_dp], ax, reshape([0.30_dp, 0.28_dp, 0.25_dp, 0.24_dp, 0.22_dp, &
                                      0.21_dp, 0.21_dp, 0.20_dp, 0.22_dp, 0.205_dp], [2, 5]))
      chain = new_option_chain([0.5_dp, 1.0_dp], [100.0_dp, 101.0_dp], [vec_t([80.0_dp, 100.0_dp, 120.0_dp]), &
                               vec_t([75.0_dp, 101.0_dp, 130.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'C ', 'C '])], discfactors=[0.98_dp, 0.95_dp])
      do k = 1, 2
         vp = local_vol_pde_pricer_t(steps_per_interval=40)
         if (k == 2) vp%theta = 0.5_dp
         vr = vp%price_chain_detailed(chain, surface)
         dg = [vr%expiries(1)%mass, vr%expiries(1)%normalized_forward, vr%expiries(1)%negative_mass, &
               vr%expiries(1)%max_parity_error, vr%expiries(2)%mass, vr%expiries(2)%normalized_forward, &
               vr%expiries(2)%negative_mass, vr%expiries(2)%max_parity_error, vr%peak_negative_mass, &
               real(size(vr%steps), dp)]
         if (k == 1) then
            call compare('pde_lv_start', flatten(vr%prices), 1e-9_dp, 1e-10_dp)
            call compare('pde_lv_start_diag', dg, 1e-6_dp, 1e-14_dp)
         else
            call compare('pde_lv_cn', flatten(vr%prices), 1e-9_dp, 1e-10_dp)
            call compare('pde_lv_cn_diag', dg, 1e-6_dp, 1e-14_dp)
         end if
      end do
      ax = new_grid1d(100.0_dp*exp(linspace(-0.6_dp, 0.6_dp, 7)))
      surface = new_local_vol_surface([1.0_dp], ax, reshape(0.2_dp + 0.05_dp*linspace(1.0_dp, -1.0_dp, 7), [1, 7]), &
                                      COORD_LEVEL)
      chain = new_option_chain([0.5_dp, 1.0_dp], [100.0_dp, 100.0_dp], [vec_t([90.0_dp, 100.0_dp, 110.0_dp]), &
                               vec_t([80.0_dp, 100.0_dp, 125.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'C ', 'C '])], discfactors=[0.98_dp, 0.95_dp])
      vp = local_vol_pde_pricer_t(steps_per_interval=40)
      vr = vp%price_chain_detailed(chain, surface)
      call compare('pde_lv_level', flatten(vr%prices), 1e-9_dp, 1e-10_dp)
   end subroutine pde_cases

   subroutine check_diag1(key, dd)
      character(len=*), intent(in) :: key
      type(pde_diagnostics_t), intent(in) :: dd
      real(dp) :: m, e, nm
      m = dd%mass; e = dd%expected_mass; nm = dd%negative_mass
      if (m /= m) m = 0.0_dp
      if (e /= e) e = 0.0_dp
      if (nm /= nm) nm = 0.0_dp
      call compare(key, [m, e, nm, real(dd%one_sided_nodes, dp), dd%left_boundary_residual, &
                   dd%right_boundary_residual], 1e-10_dp, 1e-14_dp)
   end subroutine check_diag1

   subroutine jump_cases()
      type(grid1d_t) :: g, level, gx, gy
      type(tensor_grid2d_t) :: tensor, tg
      type(translation_jump_t) :: jump, lj
      type(jump_step_result_t) :: r
      type(exponential_jump_kernel_t) :: k, kx, ky, kd, kyz
      type(exponential_jump_process_t) :: process, process2
      type(static_provider_1d_t) :: p1
      type(static_provider_2d_t) :: p2
      type(pde1d_solver_t) :: s1
      type(pde2d_adi_solver_t) :: s2
      type(pde_solution_1d_t) :: sol
      type(pde_solution_2d_t) :: sol2
      type(boundary_set_2d_t) :: natural
      type(prepared_forward_steps_t) :: pfs
      real(dp), allocatable :: density(:), payoff(:), tv(:, :), v2(:, :), w(:), state(:)
      real(dp) :: tail, peak
      real(dp), parameter :: means(4) = [0.0_dp, 0.36_dp, 5.0_dp, 37.2_dp]
      character(len=5), parameter :: sides(2) = ['down ', 'up   '], exteriors(2) = ['clamp', 'zero ']
      integer :: i, j, dirn
      if (.not. has_key('jump_pdtrc')) then
         call compare('jump_pdtrc', [0.0_dp], 0.0_dp, 0.0_dp)
         return
      end if
      call compare('jump_pdtrc', [pdtrc(0, 0.3_dp), pdtrc(3, 0.3_dp), pdtrc(5, 5.0_dp), pdtrc(12, 5.0_dp), &
                   pdtrc(40, 37.2_dp), pdtrc(80, 37.2_dp)], 1e-13_dp, 0.0_dp)
      do i = 1, 4
         call poisson_weights(means(i), 1e-14_dp, 10000, w, tail)
         call compare('jump_weights_'//achar(47 + i), [real(size(w), dp), tail, w], 1e-12_dp, 1e-300_dp)
      end do
      call compare('jump_compensator', [log_forward_jump_compensator(0.9_dp, -0.35_dp), &
                   log_forward_jump_compensator(2.0_dp, 1e-7_dp)], 1e-14_dp, 0.0_dp)
      g = grid1d_concentrated(-3.0_dp, 3.0_dp, 121, 0.2_dp, 0.5_dp)
      density = exp(-0.5_dp*(g%nodes/0.3_dp)**2)
      payoff = max(exp(g%nodes) - 1.0_dp, 0.0_dp)
      jump = new_translation_jump(g, 0.9_dp, -0.35_dp)
      do dirn = 1, 2
         if (dirn == PDE_FORWARD) then
            r = jump%poisson_step(density, PDE_FORWARD, 0.8_dp)
            call compare_scaled('jump_translation_fwd', r%values, 1e-12_dp)
            call compare('jump_translation_fwd_diag', [real(r%diagnostics%poisson_terms, dp), &
                         r%diagnostics%truncated_probability, r%diagnostics%mass_change, &
                         r%diagnostics%first_moment_change, r%diagnostics%lower_boundary_mass_change, &
                         r%diagnostics%negative_mass], 1e-10_dp, 1e-14_dp)
         else
            r = jump%poisson_step(payoff, PDE_BACKWARD, 0.8_dp)
            call compare_scaled('jump_translation_bwd', r%values, 1e-12_dp)
         end if
      end do
      level = new_grid1d(linspace(0.0_dp, 3.0_dp, 61))
      lj = new_translation_jump(level, 1.5_dp, 0.2_dp, JUMP_LEVEL_MULTIPLICATIVE)
      r = lj%explicit_step(exp(-level%nodes), PDE_FORWARD, 0.5_dp)
      call compare_scaled('jump_level_explicit', r%values, 1e-12_dp)
      r = lj%translation_step(level%nodes**2, PDE_BACKWARD)
      call compare_scaled('jump_level_translate_bwd', r%values, 1e-12_dp)
      tensor = new_tensor_grid2d(grid1d_uniform(-1.0_dp, 1.0_dp, 9), g)
      allocate (tv(9, 121))
      do i = 1, 9
         tv(i, :) = (1.0_dp + real(i - 1, dp)/8.0_dp)*density
      end do
      tv = spread(linspace(1.0_dp, 2.0_dp, 9), 2, 121)*spread(density, 1, 9)
      call compare_scaled('jump_tensor_y', c_order(jump%poisson_step_tensor(tv, tensor, 2, PDE_FORWARD, 0.3_dp)), &
                          1e-12_dp)
      call compare_scaled('jump_tensor_gen', c_order(jump%apply_tensor_generator(tv, tensor, 2, PDE_BACKWARD)), &
                          1e-12_dp)
      do i = 1, 2
         do j = 1, 2
            k = new_exponential_jump_kernel(g, 4.0_dp, i, j)
            call compare_scaled('jump_kernel_'//trim(sides(i))//'_'//trim(exteriors(j)), &
                                [k%apply_vector(payoff, PDE_BACKWARD), k%apply_vector(density, PDE_FORWARD), &
                                 k%exterior_mass(density)], 1e-12_dp)
         end do
      end do
      gx = grid1d_concentrated(-1.0_dp, 1.0_dp, 11, 0.0_dp, 0.4_dp)
      gy = grid1d_uniform(0.0_dp, 2.0_dp, 7)
      kx = new_exponential_jump_kernel(gx, 3.0_dp, JUMP_DOWN, EXTERIOR_ZERO)
      ky = new_exponential_jump_kernel(gy, 5.0_dp, JUMP_UP, EXTERIOR_CLAMP)
      v2 = spread(exp(-gx%nodes**2), 2, 7)*spread(1.0_dp + gy%nodes, 1, 11)
      call compare_scaled('jump_common', [c_order(apply_common_exponential_jump(v2, kx, ky, PDE_FORWARD)), &
                          c_order(apply_common_exponential_jump(v2, kx, ky, PDE_BACKWARD))], 1e-12_dp)

      ! exponential jumps in the 1-D solver
      kd = new_exponential_jump_kernel(g, 6.0_dp, JUMP_DOWN, EXTERIOR_ZERO)
      process = new_exponential_jump_process(g, x_kernel=kd, x_intensity=1.2_dp)
      p1%coefficients = pde1d_constant_coefficients(121, 0.02_dp, -0.02_dp + 1.2_dp*(1.0_dp - 6.0_dp/7.0_dp), 0.01_dp)
      p1%is_time_dependent = .false.
      s1%config%theta = 0.5_dp
      sol = s1%solve(g, p1, pair_natural(), PDE_FORWARD, linspace(0.0_dp, 0.5_dp, 21), g%project_delta(0.0_dp), &
                     jump=process)
      associate (d => sol%diagnostics(size(sol%diagnostics)))
         call compare_scaled('jump_solver1_fwd', [sol%values, d%jump_killed_mass, d%jump_truncated_probability, &
                             d%expected_mass], 1e-11_dp)
      end associate
      sol = s1%solve(g, p1, pair_dirichlet(0.0_dp, payoff(121)), PDE_BACKWARD, linspace(0.0_dp, 0.5_dp, 21), payoff, &
                     jump=process)
      call compare_scaled('jump_solver1_bwd', sol%values, 1e-11_dp)
      ! exponential jumps in the 2-D solver
      tg = new_tensor_grid2d(gx, gy)
      kyz = new_exponential_jump_kernel(gy, 5.0_dp, JUMP_UP, EXTERIOR_ZERO)
      process2 = new_exponential_jump_process(gx, gy, kx, 0.7_dp, kyz, 0.4_dp, 0.5_dp)
      p2%coefficients = pde2d_constant_coefficients(11, 7, 0.03_dp, -0.01_dp, 0.05_dp, 0.02_dp, 0.01_dp, 0.02_dp)
      p2%is_time_dependent = .false.
      natural%x = pair_natural(); natural%y = pair_natural()
      s2%config%theta = 0.6_dp
      sol2 = s2%solve(tg, p2, natural, PDE_FORWARD, linspace(0.0_dp, 0.4_dp, 11), tg%project_delta(0.0_dp, 1.0_dp), &
                      jump=process2)
      associate (d => sol2%diagnostics(size(sol2%diagnostics)))
         call compare_scaled('jump_solver2_fwd', [c_order(sol2%values), d%jump_killed_mass, &
                             d%jump_truncated_probability, d%expected_mass, d%mass], 1e-11_dp)
      end associate
      sol2 = s2%solve(tg, p2, natural, PDE_BACKWARD, linspace(0.0_dp, 0.4_dp, 11), v2, jump=process2)
      call compare_scaled('jump_solver2_bwd', c_order(sol2%values), 1e-11_dp)
      do i = 0, 1
         p2%coefficients = pde2d_constant_coefficients(11, 7, 0.03_dp, -0.01_dp, 0.05_dp, 0.02_dp, 0.01_dp, &
                                                       0.02_dp*i)
         sol2 = s2%solve(tg, p2, natural, PDE_FORWARD, linspace(0.0_dp, 0.4_dp, 11), &
                         tg%project_delta(0.1_dp, 1.0_dp), forward_x_jump=fixed_x_jump_t(1.3_dp, -0.15_dp))
         associate (d => sol2%diagnostics(size(sol2%diagnostics)))
            call compare_scaled('jump_fixed_x_'//achar(48 + i), [c_order(sol2%values), d%jump_clamped_mass, &
                                d%expected_mass], 1e-11_dp)
         end associate
      end do
      ! prepared forward steps and a Strang split step
      p1%coefficients = pde1d_constant_coefficients(121, 0.02_dp, -0.02_dp, 0.0_dp)
      pfs = new_prepared_forward_steps(g, p1, pair_natural())
      state = g%project_delta(0.0_dp)
      peak = pfs%advance([0.0_dp, 0.01_dp, 0.02_dp, 0.05_dp, 0.08_dp, 0.11_dp], 0.5_dp, state)
      call compare_scaled('jump_prepared_forward', [state, peak], 1e-12_dp)
      strang_operator = build_operator1d(g, p1%coefficients, pair_natural())
      call compare_scaled('jump_strang', strang_split_step(density, PDE_FORWARD, 0.05_dp, jump, strang_diffusion), &
                          1e-12_dp)
   end subroutine jump_cases

   !> LSV model queries, the LSV path of the LogSV PDE pricer and parametric local vol
   subroutine lsv_cases()
      type(leverage_surface_t) :: surface, lev
      type(lsv_model_t) :: model
      type(logsv_params_t) :: params, prm
      type(fixed_log_forward_jump_t) :: jump
      type(tensor_grid2d_t) :: small, g2
      type(pde2d_coefficients_t) :: c
      type(option_chain_t) :: chain, chain3
      type(logsv_pde_pricer_t) :: lp
      type(parametric_local_vol_t) :: f(5)
      type(local_vol_surface_t) :: lv
      type(local_vol_pde_pricer_t) :: vp
      type(local_vol_pde_result_t) :: vr
      real(dp), allocatable :: v(:), knots(:), ends(:), loadings(:)
      real(dp) :: points(5), times(7), x(5)
      character(len=8), parameter :: names(5) = [character(len=8) :: 'flat', 'skew', 'smile', 'product', 'wing']
      integer :: i

      surface = new_leverage_surface([0.25_dp, 1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 5), &
                                     transpose(reshape([1.3_dp, 1.1_dp, 1.0_dp, 0.95_dp, 0.9_dp, &
                                                        1.2_dp, 1.05_dp, 1.0_dp, 0.97_dp, 0.94_dp], [5, 2])))
      points = [-1.5_dp, -0.3_dp, 0.0_dp, 0.45_dp, 1.2_dp]
      call compare('lsv_surface_eval', [surface%evaluate(0.0_dp, points), surface%evaluate(0.25_dp, points), &
                   surface%evaluate(0.3_dp, points), surface%evaluate(2.0_dp, points)], 1e-15_dp, 1e-15_dp)

      params = logsv_params(0.40_dp, 0.34_dp, 2.0_dp, 3.0_dp, -0.40_dp, 0.65_dp)
      call params%set_vol_backbone([0.1_dp, 0.5_dp, 2.0_dp], [1.1_dp, 0.9_dp, 1.0_dp])
      jump = fixed_log_forward_jump_t(intensity=0.6_dp, jump_size=-0.12_dp)
      model = new_lsv_model(params, surface, jump)
      times = [0.0_dp, 0.1_dp, 0.2_dp, 0.25_dp, 0.6_dp, 1.5_dp, 3.0_dp]
      call compare('lsv_knots', model%time_knots(), 1e-15_dp, 1e-15_dp)
      v = [(model%volatility_scale(times(i)), i = 1, 7)]
      call compare('lsv_scale', v, 1e-15_dp, 1e-15_dp)
      v = [(model%max_return_loading(times(i)), i = 1, 7)]
      call compare('lsv_max_loading', v, 1e-15_dp, 0.0_dp)
      call compare('lsv_loading', [model%return_loading(0.2_dp, points), model%return_loading(0.6_dp, points), &
                   model%return_loading(3.0_dp, points)], 1e-15_dp, 1e-15_dp)
      call compare('lsv_compensator', [jump_compensator(jump)], 1e-15_dp, 0.0_dp)
      small = new_tensor_grid2d(grid1d_uniform(-1.0_dp, 1.0_dp, 5), new_grid1d([0.0_dp, 0.2_dp, 0.4_dp, 0.8_dp]))
      c = model%continuous_coefficients(0.6_dp, small)
      call compare('lsv_coefficients', [c_order(c%variance_x), c_order(c%drift_x), c_order(c%variance_y), &
                   c_order(c%drift_y), c_order(c%covariance_xy)], 1e-14_dp, 1e-16_dp)

      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 102.0_dp], [vec_t([85.0_dp, 100.0_dp, 115.0_dp]), &
                               vec_t([70.0_dp, 100.0_dp, 140.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.99_dp, 0.96_dp])
      params = logsv_params(0.4_dp, 0.35_dp, 2.0_dp, 3.0_dp, -0.4_dp, 0.9_dp)

      lp = logsv_pde_pricer_t(steps_per_interval=[40, 24])
      call lsv_pde_case('lsv_unit', lp, new_lsv_model(params), chain)

      prm = params
      call prm%set_vol_backbone([0.1_dp, 0.5_dp, 2.0_dp], [1.15_dp, 0.9_dp, 1.05_dp])
      model = new_lsv_model(prm)
      knots = model%time_knots()
      ends = union_sorted(pack(knots, knots > 0.0_dp .and. knots < 1.0_dp), [0.25_dp, 1.0_dp])
      loadings = [(model%max_return_loading(ends(i)), i = 1, size(ends))]
      g2 = logsv_pde_default_grid(model%params, chain, maxval(loadings), maxval(loadings, mask=ends <= 0.25_dp))
      call compare('lsv_backbone_grid', [g2%x%nodes, g2%y%nodes], 1e-13_dp, 1e-15_dp)
      lp = logsv_pde_pricer_t(steps_per_interval=[32, 24])
      call lsv_pde_case('lsv_backbone', lp, model, chain)

      lev = new_leverage_surface([0.1_dp, 0.5_dp, 1.0_dp], grid1d_uniform(-1.5_dp, 1.5_dp, 7), &
                                 transpose(reshape([1.25_dp, 1.15_dp, 1.05_dp, 1.0_dp, 0.96_dp, 0.93_dp, 0.9_dp, &
                                                    1.2_dp, 1.1_dp, 1.03_dp, 1.0_dp, 0.97_dp, 0.95_dp, 0.93_dp, &
                                                    1.15_dp, 1.08_dp, 1.02_dp, 1.0_dp, 0.98_dp, 0.96_dp, 0.95_dp], [7, 3])))
      lp = logsv_pde_pricer_t(steps_per_interval=[20], quadratic_start=.false.)
      lp%grid = new_tensor_grid2d(grid1d_concentrated(-2.0_dp, 2.0_dp, 81, 0.0_dp, 0.2_dp), &
                                  grid1d_concentrated(0.0_dp, 2.0_dp, 51, 0.4_dp, 0.1_dp))
      lp%has_grid = .true.
      call lsv_pde_case('lsv_surface', lp, new_lsv_model(prm, lev), chain)

      model = new_lsv_model(params, jump=fixed_log_forward_jump_t(intensity=0.8_dp, jump_size=-0.15_dp))
      g2 = logsv_pde_default_grid(params, chain, 1.0_dp, jump=model%jump)
      call compare('lsv_jump_grid', [g2%x%nodes, g2%y%nodes], 1e-13_dp, 1e-15_dp)
      lp = logsv_pde_pricer_t(steps_per_interval=[32, 24])
      call lsv_pde_case('lsv_jump', lp, model, chain)

      ! parametric local volatility
      x = [-0.8_dp, -0.2_dp, 0.0_dp, 0.3_dp, 0.9_dp]
      f(1) = new_parametric_local_vol(LV_FLAT, [0.25_dp])
      f(2) = new_parametric_local_vol(LV_SKEW, [0.25_dp, -2.0_dp], weight=0.3_dp)
      f(3) = new_parametric_local_vol(LV_SMILE, [0.2_dp, 1.5_dp])
      f(4) = new_parametric_local_vol(LV_PRODUCT, [0.22_dp, -1.5_dp, 1.2_dp])
      f(5) = new_parametric_local_vol(LV_WING, [0.2_dp, -0.1_dp, 0.15_dp, 0.3_dp, 0.1_dp])
      do i = 1, 5
         call compare('plv_'//trim(names(i)), [f(i)%evaluate(x), f(i)%half_variance(x)], 1e-14_dp, 1e-16_dp)
      end do
      lv = local_vol_surface_from_parametric_slices([0.5_dp, 1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 9), [f(2), f(4)])
      call compare('plv_surface', c_order(lv%values), 1e-14_dp, 1e-16_dp)
      chain3 = new_option_chain([0.5_dp, 1.0_dp], [100.0_dp, 101.0_dp], [vec_t([80.0_dp, 100.0_dp, 120.0_dp]), &
                                vec_t([75.0_dp, 101.0_dp, 130.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                                cvec_t(['P ', 'C ', 'C '])], discfactors=[0.98_dp, 0.95_dp])
      vp = local_vol_pde_pricer_t(steps_per_interval=40)
      vr = vp%price_chain_detailed(chain3, lv)
      call compare('plv_prices', flatten(vr%prices), 1e-9_dp, 1e-10_dp)
   end subroutine lsv_cases

   !> Student-t and inverse-gamma/normal terminal laws
   subroutine terminal_cases()
      real(dp) :: xs(5), cases(4, 4), strikes(5), nus(3), alphas(4), ks(6), prm(5, 3)
      real(dp), allocatable :: v(:), nodes(:), weights(:)
      integer :: i, j, k, orders(4)
      character(len=2) :: ot
      character(len=32) :: key
      character(len=8), parameter :: law_keys(3) = [character(len=8) :: '2.5', '4.5', '10.0']
      character(len=8), parameter :: rule_keys(4) = [character(len=8) :: '8_0.5', '40_2.0', '256_1.5', '256_4.0']
      type(option_chain_t) :: chain, btc_chain
      type(tdist_params_t) :: tp
      type(tdist_params_t), allocatable :: fits(:)
      type(inverse_gamma_model_t) :: m
      real(dp) :: d, df
      call compare('tdist_betainc', [betainc(2.25_dp, 0.5_dp, 0.3_dp), betainc(1.5_dp, 0.5_dp, 0.97_dp), &
                   betainc(5.0_dp, 0.5_dp, 0.001_dp), betainc(2.0_dp, 3.0_dp, 0.6_dp), betainc(10.0_dp, 0.5_dp, 0.999_dp)], &
                   1e-13_dp, 1e-300_dp)
      xs = [-1.2_dp, -0.3_dp, 0.0_dp, 0.15_dp, 0.8_dp]
      nus = [2.5_dp, 4.5_dp, 10.0_dp]
      do k = 1, 3
         v = [(pdf_tdist(xs(i), 0.05_dp, 0.3_dp, nus(k), 0.5_dp), i = 1, 5), &
              (cdf_tdist(xs(i), 0.05_dp, 0.3_dp, nus(k), 0.5_dp), i = 1, 5), &
              (cum_mean_tdist(xs(i), 0.05_dp, 0.3_dp, nus(k), 0.5_dp), i = 1, 5)]
         call compare('tdist_law_'//trim(law_keys(k)), v, 1e-12_dp, 1e-300_dp)
      end do
      cases = reshape([0.0_dp, 0.2_dp, 3.0_dp, 0.25_dp, 0.03_dp, 0.5_dp, 4.5_dp, 1.0_dp, &
                       0.05_dp, 1.2_dp, 2.5_dp, 2.0_dp, -0.01_dp, 0.8_dp, 8.0_dp, 0.5_dp], [4, 4])
      call compare('tdist_drift', [(imply_drift_tdist(cases(1, i), cases(2, i), cases(3, i), cases(4, i)), i = 1, 4)], &
                   1e-8_dp, 1e-11_dp)
      call compare('tdist_default', [(compute_default_prob_tdist(cases(4, i), cases(2, i), cases(3, i), cases(1, i)), &
                                       i = 1, 4)], 1e-8_dp, 1e-14_dp)
      call compare('tdist_forward', [(compute_forward_tdist(100.0_dp, cases(4, i), cases(2, i), cases(3, i), cases(1, i)), &
                                       i = 1, 4)], 1e-10_dp, 1e-10_dp)
      strikes = [60.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 150.0_dp]
      v = [real(dp) ::]
      do i = 1, 4
         do k = 1, 2
            ot = merge('C ', 'P ', k == 1)
            v = [v, (compute_vanilla_price_tdist(100.0_dp, strikes(j), cases(4, i), cases(2, i), cases(3, i), ot, &
                                                 cases(1, i)), j = 1, 5)]
         end do
      end do
      call compare('tdist_prices', v, 1e-8_dp, 1e-9_dp)
      call compare('tdist_prices_flat', [(compute_vanilla_price_tdist(100.0_dp, strikes(j), 1.0_dp, 0.4_dp, 4.0_dp, &
                   merge('C ', 'P ', mod(j, 2) == 1), 0.02_dp, is_compute_risk_neutral_mu=.false.), j = 1, 5)], &
                   1e-12_dp, 1e-12_dp)
      call compare('tdist_ivs', [infer_implied_vol_tdist(100.0_dp, 0.5_dp, 90.0_dp, 3.0_dp, 0.01_dp, 'P', 4.5_dp), &
                   infer_implied_vol_tdist(100.0_dp, 0.5_dp, 100.0_dp, 9.0_dp, 0.01_dp, 'C', 4.5_dp), &
                   infer_implied_vol_tdist(100.0_dp, 0.5_dp, 120.0_dp, 2.5_dp, 0.01_dp, 'C', 4.5_dp)], 1e-8_dp, 1e-10_dp)
      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 101.0_dp], [vec_t([80.0_dp, 100.0_dp, 120.0_dp]), &
                               vec_t([70.0_dp, 100.0_dp, 140.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.995_dp, 0.97_dp])
      tp = tdist_params_t(drift=0.02_dp, vol=0.35_dp, nu=4.0_dp, ttm=1.0_dp)
      call compare('tdist_chain', flatten(tdist_price_chain(chain, tp)), 1e-12_dp, 1e-12_dp)
      call compare('tdist_chain_iv', flatten(tdist_compute_model_ivols_for_chain(chain, tp)), 1e-9_dp, 1e-10_dp)
      d = imply_drift_tdist(0.03_dp, 0.4_dp, 5.0_dp, 0.5_dp)
      tp = tdist_params_t(drift=d, vol=0.4_dp, nu=5.0_dp, ttm=0.5_dp)
      chain = slice_to_chain(0.5_dp, 100.0_dp, [70.0_dp, 95.0_dp, 100.0_dp, 130.0_dp], ['P ', 'P ', 'C ', 'C '], &
                             discfactor=exp(-0.03_dp*0.5_dp))
      call compare('tdist_terminal', [tdist_terminal_price_european(tp, chain), tdist_terminal_implied_vols(tp, chain)], &
                   1e-8_dp, 1e-9_dp)
      btc_chain = get_btc_test_chain_data()
      fits = tdist_calibrate_model_params_to_chain(btc_chain)
      call compare('tdist_calib', [(fits(i)%vol, fits(i)%nu, fits(i)%drift, i = 1, size(fits))], 2e-3_dp, 1e-4_dp)

      orders = [8, 40, 256, 256]
      alphas = [0.5_dp, 2.0_dp, 1.5_dp, 4.0_dp]
      do k = 1, 4
         call gen_laguerre_rule(orders(k), alphas(k), nodes, weights)
         call compare('ig_rule_'//trim(rule_keys(k)), [nodes, weights], 1e-10_dp, 1e-14_dp)
      end do
      prm = reshape([3.0_dp, 0.08_dp, 1.0_dp, -0.5_dp, 1.0_dp, 1.8_dp, 0.02_dp, 0.6_dp, 0.3_dp, 0.25_dp, &
                     6.0_dp, 0.5_dp, 0.3_dp, 0.0_dp, 2.0_dp], [5, 3])
      ks = [50.0_dp, 80.0_dp, 100.0_dp, 100.0_dp, 125.0_dp, 200.0_dp]
      do k = 1, 3
         m = new_inverse_gamma_model(inverse_gamma_params_t(prm(1, k), prm(2, k), prm(3, k), prm(4, k), prm(5, k)))
         df = exp(-0.02_dp*prm(5, k))
         chain = slice_to_chain(prm(5, k), 100.0_dp, ks, ['P ', 'P ', 'C ', 'P ', 'C ', 'C '], discfactor=df)
         call compare('ig_model_'//achar(iachar('a') + k - 1), [m%martingale_shift(df), m%default_probability(df), &
                      m%mean_mixing_variance, m%price_european(chain), m%implied_vols(chain)], 1e-9_dp, 1e-11_dp)
      end do
      chain = slice_to_chain(1.0_dp, 100.0_dp, [70.0_dp, 100.0_dp, 130.0_dp], ['P ', 'C ', 'C '], discfactor=0.97_dp)
      call compare('ig_chain', flatten(inverse_gamma_price_chain(chain, inverse_gamma_params_t(3.0_dp, 0.08_dp, 1.0_dp, &
                   -0.5_dp, 1.0_dp), quadrature_order=64)), 1e-9_dp, 1e-11_dp)
   end subroutine terminal_cases

   !> Hawkes jump-diffusion Fourier prices, risk kernel and seeded Monte Carlo
   subroutine hawkes_cases()
      type(option_chain_t) :: chain, small
      type(hawkes_jd_params_t) :: p, gp
      type(rng_t) :: rng
      type(vec_t), allocatable :: pr(:), se(:)
      real(dp), allocatable :: norm(:), fwd(:), x(:), lp(:), lm(:)
      integer, parameter :: n = 64
      chain = new_option_chain([1.0_dp/52.0_dp, 0.25_dp], [100.0_dp, 101.0_dp], [vec_t([90.0_dp, 100.0_dp, 110.0_dp]), &
                               vec_t([70.0_dp, 100.0_dp, 140.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.999_dp, 0.99_dp])
      call compare('hawkes_prices', flatten(hawkes_price_chain(chain, p)), 1e-9_dp, 1e-10_dp)
      call compare('hawkes_ivs', flatten(hawkes_compute_model_ivols_for_chain(chain, p)), 1e-8_dp, 1e-10_dp)
      call compare('hawkes_conds', [p%jump1_cond(), p%jump2_cond(), p%compensator_p(), p%compensator_m()], &
                   1e-14_dp, 1e-15_dp)
      gp%sigma = 0.5_dp
      gp%has_gamma = .true.
      gp%risk_premia_gamma = 0.4_dp
      call hawkesjd_forwards_under_risk_kernel(gp, 0.4_dp, chain, norm, fwd)
      call compare('hawkes_kernel_forwards', [norm, fwd], 1e-10_dp, 1e-12_dp)
      call compare('hawkes_gamma_prices', flatten(hawkes_price_chain(chain, gp)), 1e-8_dp, 1e-8_dp)
      call rng%seed(7)
      allocate (x(n), lp(n), lm(n))
      x = 0.0_dp
      lp = p%lambda_p
      lm = p%lambda_m
      call simulate_hawkesjd_terminal(0.02_dp, x, lp, lm, p, rng)
      call compare('hawkes_mc_terminal', [x, lp, lm], 1e-12_dp, 1e-13_dp)
      small = new_option_chain([0.01_dp, 0.03_dp], [100.0_dp, 100.0_dp], [vec_t([95.0_dp, 100.0_dp, 105.0_dp]), &
                               vec_t([90.0_dp, 100.0_dp, 110.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'C ', 'C '])], discfactors=[1.0_dp, 0.999_dp])
      call rng%seed(11)
      call hawkesjd_mc_chain_pricer(small, p, pr, se, nb_path=500, rng=rng)
      call compare('hawkes_mc_chain', [flatten(pr), flatten(se)], 1e-11_dp, 1e-12_dp)
   end subroutine hawkes_cases

   function regime_params(closure) result(p)
      integer, intent(in) :: closure
      type(regime_switch_params_t) :: p
      type(regime_dynamics_t) :: d(2)
      d(1) = regime_dynamics_t(theta=0.15_dp, kappa1=2.6949_dp, kappa2=10.0107_dp, beta=-1.5082_dp, volvol=0.8503_dp)
      d(2) = d(1)
      d(2)%theta = 0.225_dp
      p = new_regime_switch_params(0.15_dp, d, [regime_transition_t(0.10_dp, -0.25_dp/0.75_dp), &
                                   regime_transition_t(1.00_dp, 0.15_dp/1.15_dp)], &
                                   crra_risk_premia_t(utility_power=-0.5_dp, agent_horizon=3.0_dp, closure=closure))
   end function regime_params

   !> regime-switching LogSV equilibrium, induced state, transforms and chain prices
   subroutine regime_cases()
      type(regime_switch_params_t) :: p
      type(equilibrium_solution_t) :: eq
      type(risk_neutral_state_t) :: st
      type(option_chain_t) :: chain
      type(state_conditional_chain_t) :: res
      type(vec_t), allocatable :: g(:), sp(:)
      complex(dp), allocatable :: phi(:), lm(:, :)
      real(dp), allocatable :: v(:)
      real(dp) :: hz(4), sig(3)
      character(len=4), parameter :: tags(2) = [character(len=4) :: 'lin', 'quad']
      integer :: k, r, i
      hz = [0.0_dp, 0.37_dp, 1.5_dp, 3.0_dp]
      sig = [0.08_dp, 0.15_dp, 0.3_dp]
      do k = 1, 2
         p = regime_params(k)
         eq = solve_regime_switch_equilibrium(p)
         v = [real(dp) ::]
         do i = 1, 4
            v = [v, c_order(transpose(eq%coefficients(hz(i))))]
         end do
         call compare('regime_eq_'//trim(tags(k)), v, 1e-8_dp, 1e-11_dp)
         v = [real(dp) ::]
         do r = 1, 2
            st = evaluate_risk_neutral_state(p, eq, 2.2_dp, sig, r)
            v = [v, st%volatility_drift, st%transition_intensity, st%mean_log_jump, st%arithmetic_jump_mean, &
                 st%volatility_loading, st%log_timing_ratio]
         end do
         call compare('regime_state_'//trim(tags(k)), v, 1e-8_dp, 1e-11_dp)
      end do
      p = regime_params(CLOSURE_LOG_LINEAR)
      eq = solve_regime_switch_equilibrium(p)
      phi = get_phi_grid(.true., 9, 0.15_dp*sqrt(0.25_dp))
      lm = compute_regime_switch_log_mgf_grid(p, 0.25_dp, phi, eq, expansion_order=EXPANSION_FIRST)
      call compare('regime_mgf_first', [c_order(real(lm, dp)), c_order(aimag(lm))], 1e-6_dp, 1e-8_dp)
      lm = compute_regime_switch_log_mgf_grid(p, 0.25_dp, phi, eq, expansion_order=EXPANSION_SECOND)
      call compare('regime_mgf_second', [c_order(real(lm, dp)), c_order(aimag(lm))], 1e-6_dp, 1e-8_dp)
      lm = compute_regime_switch_log_mgf_grid(p, 0.5_dp, phi, eq, risk_premia_scales_t(0.5_dp, 1.2_dp, 0.0_dp, 0.7_dp))
      call compare('regime_mgf_scaled', [c_order(real(lm, dp)), c_order(aimag(lm))], 1e-6_dp, 1e-8_dp)
      chain = new_option_chain([1.0_dp/12.0_dp, 0.5_dp], [100.0_dp, 100.5_dp], [vec_t([90.0_dp, 100.0_dp, 108.0_dp]), &
                               vec_t([75.0_dp, 100.0_dp, 120.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.998_dp, 0.985_dp])
      call regime_switch_logsv_chain_pricer(p, chain, g, sp, eq, max_phi=201)
      call compare('regime_chain', [flatten(g), flatten(sp)], 1e-6_dp, 1e-6_dp)
      res%growth_prices = g
      res%stress_prices = sp
      call compare('regime_chain_ivs', [flatten(chain%compute_model_ivols_from_chain_data(g)), &
                   flatten(chain%compute_model_ivols_from_chain_data(sp))], 1e-6_dp, 1e-7_dp)
   end subroutine regime_cases

   !> pass if Monte Carlo means agree within 4.5 combined standard errors; got and the
   !> reference hold (mean, standard error) pairs, followed by n_exact values compared to atol
   subroutine compare_mc(key, got, n_exact, atol)
      character(len=*), intent(in) :: key
      real(dp), intent(in) :: got(:)
      integer, intent(in) :: n_exact
      real(dp), intent(in) :: atol
      real(dp), allocatable :: ref(:)
      logical :: found
      real(dp) :: worst, z
      integer :: i, npair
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
      npair = (size(got) - n_exact)/2
      worst = 0.0_dp
      do i = 1, npair
         z = abs(got(2*i - 1) - ref(2*i - 1))/sqrt(got(2*i)**2 + ref(2*i)**2)
         worst = max(worst, z/4.5_dp)
      end do
      do i = 2*npair + 1, size(got)
         worst = max(worst, abs(got(i) - ref(i))/atol)
      end do
      if (worst <= 1.0_dp .and. all(is_finite(got))) then
         n_pass = n_pass + 1
         write (*, '(a,a,t52,a,f6.2)') 'PASS ', key, 'MC tolerance multiple ', worst
      else
         n_fail = n_fail + 1
         write (*, '(a,a,t52,a,f6.2)') 'FAIL ', key, 'MC tolerance multiple ', worst
      end if
   end subroutine compare_mc

   !> pair-mean (antithetic) sample mean and standard error
   function mean_se(x) result(r)
      real(dp), intent(in) :: x(:)
      real(dp) :: r(2)
      real(dp), allocatable :: y(:)
      integer :: h
      h = size(x)/2
      y = 0.5_dp*(x(:h) + x(h + 1:2*h))
      r(1) = sum(y)/h
      r(2) = sqrt(sum((y - r(1))**2)/(h - 1))/sqrt(real(h, dp))
   end function mean_se

   !> TGARCH recursion and correlated local-vol basket
   subroutine discrete_cases()
      type(tgarch_params_t) :: p
      type(tgarch_limit_params_t) :: lim
      type(tgarch_terminal_t) :: t
      type(correlated_local_vol_model_t) :: bm
      type(local_vol_surface_t) :: sa, sb
      type(quanto_provider_1d_t) :: prov
      type(pde1d_coefficients_t) :: c
      type(basket_paths_t) :: paths
      real(dp), allocatable :: v(:), m(:), q(:), la(:), lb(:)
      real(dp) :: dt1, dt2, dt3, cov
      integer :: n1, n2, n3, k, j, ks(2)
      integer, parameter :: measures(3) = [TGARCH_P, TGARCH_Q_EXACT, TGARCH_Q_LIMIT]
      p = new_tgarch_params(0.2_dp, 4.0_dp, 4.0_dp, -1.0_dp, 1.0_dp, 0.2_dp, r=0.03_dp, gamma0=0.4_dp, gamma1=0.5_dp, &
                            eta0=0.3_dp, eta1=-0.8_dp, spot0=100.0_dp)
      lim = derive_tgarch_limit_params(p)
      call compare('tgarch_limit', [lim%kappa1_hat, lim%kappa2_hat, lim%theta_hat, lim%d0, lim%d1_hat, lim%lambda0_bar, &
                   lim%lambda1_bar, lim%vartheta, lim%drift(0.15_dp)], 1e-14_dp, 1e-15_dp)
      call tgarch_step_grid(1.0_dp, 1.0_dp/252.0_dp, n1, dt1)
      call tgarch_step_grid(0.5_dp, 0.1_dp, n2, dt2)
      call tgarch_step_grid(0.3_dp, 0.1_dp, n3, dt3)
      call compare('tgarch_grid', [real(n1, dp), dt1, real(n2, dp), dt2, real(n3, dp), dt3], 1e-15_dp, 1e-15_dp)
      allocate (m(3), q(3))
      call tgarch_exact_q_law([0.1_dp, 0.2_dp, 0.4_dp], 1.0_dp/252.0_dp, p, m, q)
      call compare('tgarch_qlaw', [m, q], 1e-14_dp, 1e-15_dp)
      v = [real(dp) ::]
      do k = 1, 3
         t = tgarch_simulate_terminal(p, measures(k), 0.5_dp, 1.0_dp/252.0_dp, 40000, 3)
         v = [v, mean_se(t%spot), mean_se(t%sigma)]
      end do
      t = tgarch_simulate_terminal(p, TGARCH_P, 0.5_dp, 1.0_dp/252.0_dp, 40000, 5, track_log_weights=.true.)
      v = [v, mean_se(exp(t%log_weights)*t%spot)]
      call compare_mc('tgarch_mc', v, 0, 1.0_dp)

      sa = new_local_vol_surface([0.5_dp, 1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 5), &
                                 transpose(reshape([0.30_dp, 0.25_dp, 0.20_dp, 0.18_dp, 0.17_dp, &
                                                    0.28_dp, 0.24_dp, 0.2_dp, 0.19_dp, 0.18_dp], [5, 2])))
      sb = new_local_vol_surface([1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 5), &
                                 reshape([0.35_dp, 0.3_dp, 0.25_dp, 0.24_dp, 0.24_dp], [1, 5]))
      bm = new_correlated_local_vol_model('t0', ['A', 'B'], ['USD', 'EUR'], 'USD', [sa, sb], [0.0_dp, 0.4_dp, 1.0_dp], &
                                          transpose(reshape([100.0_dp, 50.0_dp, 101.0_dp, 50.2_dp, 103.0_dp, 50.5_dp], &
                                                            [2, 3])), &
                                          reshape([1.0_dp, 0.6_dp, 0.6_dp, 1.0_dp], [2, 2]), [0.0_dp, 0.1_dp], &
                                          [0.0_dp, 0.5_dp])
      call compare('basket_grid', monitoring_grid(bm, [0.25_dp, 0.75_dp, 1.0_dp], 12), 1e-15_dp, 1e-15_dp)
      call compare('basket_grid_plain', monitoring_grid(bm, [0.3_dp, 1.0_dp]), 1e-15_dp, 1e-15_dp)
      call compare('basket_logfwd', c_order(bm%log_forwards([0.0_dp, 0.2_dp, 0.4_dp, 0.7_dp, 1.0_dp])), 1e-15_dp, 1e-15_dp)
      prov = bm%marginal_pde_coefficient_provider('B')
      call prov%evaluate(0.5_dp, grid1d_uniform(-1.0_dp, 1.0_dp, 9), c)
      call compare('basket_quanto', [c%variance, c%drift], 1e-14_dp, 1e-16_dp)
      paths = basket_simulate_paths(bm, [0.0_dp, 0.5_dp, 1.0_dp], lsv_mc_config_t(paths=40000, seed=41))
      call compare('basket_times', paths%observation_times, 1e-15_dp, 1e-15_dp)
      ks = [findloc(paths%observation_times, 0.5_dp, 1), findloc(paths%observation_times, 1.0_dp, 1)]
      v = [real(dp) ::]
      do k = 1, 2
         do j = 1, 2
            v = [v, mean_se(paths%assets(:, ks(k), j)), mean_se(paths%quadratic_variance(:, ks(k), j))]
         end do
      end do
      la = log(paths%assets(:, ks(2), 1))
      lb = log(paths%assets(:, ks(2), 2))
      cov = sum((la - sum(la)/size(la))*(lb - sum(lb)/size(lb)))
      v = [v, cov/sqrt(sum((la - sum(la)/size(la))**2)*sum((lb - sum(lb)/size(lb))**2))]
      call compare_mc('basket_mc', v, 1, 0.02_dp)
   end subroutine discrete_cases

   function basket_market() result(bm)
      type(correlated_local_vol_model_t) :: bm
      type(local_vol_surface_t) :: sa, sb
      sa = new_local_vol_surface([0.5_dp, 1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 5), &
                                 transpose(reshape([0.30_dp, 0.25_dp, 0.20_dp, 0.18_dp, 0.17_dp, &
                                                    0.28_dp, 0.24_dp, 0.2_dp, 0.19_dp, 0.18_dp], [5, 2])))
      sb = new_local_vol_surface([1.0_dp], grid1d_uniform(-1.0_dp, 1.0_dp, 5), &
                                 reshape([0.35_dp, 0.3_dp, 0.25_dp, 0.24_dp, 0.24_dp], [1, 5]))
      bm = new_correlated_local_vol_model('t0', ['A', 'B'], ['USD', 'EUR'], 'USD', [sa, sb], [0.0_dp, 0.4_dp, 1.0_dp], &
                                          transpose(reshape([100.0_dp, 50.0_dp, 101.0_dp, 50.2_dp, 103.0_dp, 50.5_dp], &
                                                            [2, 3])), &
                                          reshape([1.0_dp, 0.6_dp, 0.6_dp, 1.0_dp], [2, 2]), [0.0_dp, 0.1_dp], &
                                          [0.0_dp, 0.5_dp])
   end function basket_market

   !> payoffs, accumulator state and PDE quotes, barrier monitoring and BRC marks
   subroutine products_cases()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      type(correlated_local_vol_model_t) :: model
      type(accumulator_terms_t) :: terms, dec
      type(accumulator_state_t) :: st, st1, st2, live
      type(accumulator_pde_config_t) :: cfg
      type(accumulator_quote_t) :: q
      type(accumulator_value_t) :: v
      type(brc_terms_t) :: bt, past
      type(brc_state_t) :: bs
      type(brc_value_t) :: bv
      type(brc_config_t) :: bc
      real(dp) :: fix(13), pay(3), dfs(3), u(4), paid1, paid2, nan_, lv(6, 5, 2), cv(6, 5, 2)
      logical :: eligible(4, 2)
      integer :: idx(13), k
      nan_ = ieee_value(1.0_dp, ieee_quiet_nan)
      u = [80.0_dp, 95.0_dp, 100.0_dp, 110.0_dp]
      call compare('prod_vanilla', [vanilla_payoff(u, 100.0_dp, 'C'), vanilla_payoff(u, 100.0_dp, 'P')], 0.0_dp, 1e-300_dp)
      model = basket_market()
      fix = [(k/52.0_dp, k = 1, 13)]
      pay = [4.0_dp, 8.0_dp, 13.0_dp]/52.0_dp
      idx = [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 3]
      terms = new_accumulator_terms('A', DIRECTION_ACCUMULATOR, 100.0_dp, 106.0_dp, 1.0e6_dp, 'USD', fix, pay, idx)
      dec = new_accumulator_terms('A', DIRECTION_DECUMULATOR, 100.0_dp, 94.0_dp, 1.0e6_dp, 'USD', fix, pay, idx)
      call compare('acc_cash', [terms%fixing_cash([90.0_dp, 99.0_dp, 101.0_dp], 0.97_dp), &
                   dec%fixing_cash([90.0_dp, 99.0_dp, 101.0_dp], 1.03_dp)], 1e-14_dp, 1e-9_dp)
      st = accumulator_state_at_issue(terms, 't0')
      call st%advance(terms, 't1', 5.0_dp/52.0_dp, [99.0_dp, 101.0_dp, nan_, 98.0_dp, 102.0_dp], 0.97_dp, st1, paid1)
      call st%advance(terms, 't2', 6.0_dp/52.0_dp, [99.0_dp, 101.0_dp, 97.0_dp, 98.0_dp, 107.0_dp, 99.0_dp], 0.97_dp, &
                      st2, paid2)
      call compare('acc_state', [st1%fixed_unpaid, paid1, merge(1.0_dp, 0.0_dp, st1%stopped), &
                   merge(1.0_dp, 0.0_dp, st1%history_complete), st2%fixed_unpaid, paid2, merge(1.0_dp, 0.0_dp, st2%stopped), &
                   real(st2%outstanding_payments(terms) - 1, dp)], 1e-14_dp, 1e-9_dp)
      cfg = accumulator_pde_config_t(nodes=401, half_width=1.0_dp, substeps=2, max_refinements=2, pv_tolerance_bp=50.0_dp, &
                                     strike_tolerance_bp=50.0_dp)
      dfs = exp(-0.03_dp*pay)
      q = quote_accumulator_strike(terms, model, dfs, 'USD', cfg)
      call compare('acc_quote', [q%strike_ratio, q%par_residual, real(q%diagnostics%nodes, dp), q%diagnostics%half_width, &
                   real(q%diagnostics%substeps, dp), real(q%diagnostics%refinements, dp), q%diagnostics%peak_negative_mass, &
                   q%diagnostics%peak_mass_error, q%diagnostics%pv_change_bp, q%diagnostics%strike_change_bp, &
                   q%diagnostics%survival], 1e-9_dp, 2e-9_dp)
      q = quote_accumulator_strike(dec, model, dfs, 'USD', cfg)
      call compare('acc_quote_dec', [q%strike_ratio, q%par_residual, q%diagnostics%survival], 1e-9_dp, 2e-9_dp)
      live%asof = 't0'
      live%elapsed = 2.0_dp/52.0_dp
      live%fixed_unpaid = [1500.0_dp, 0.0_dp, 0.0_dp]
      v = value_accumulator(terms, live, model, 0.97_dp, dfs, 'USD', cfg)
      call compare('acc_value', [v%value, v%future_fixings_pv, v%fixed_unpaid_pv, real(v%diagnostics%refinements, dp), &
                   v%diagnostics%survival], 1e-9_dp, 1e-7_dp)

      ! deterministic bridge inputs: cumulative log steps 0.02 sin(1.7 a + 0.3), a = C-order index
      do k = 0, 59
         lv(k/10 + 1, mod(k/2, 5) + 1, mod(k, 2) + 1) = 0.02_dp*sin(1.7_dp*k + 0.3_dp)
      end do
      do k = 2, 5
         lv(:, k, :) = lv(:, k - 1, :) + lv(:, k, :)
      end do
      lv = 100.0_dp*exp(lv)
      do k = 1, 5
         cv(:, k, :) = 0.0004_dp*k - 0.0004_dp
      end do
      eligible = .true.
      eligible(2, 1) = .false.
      call compare('prod_bridge', c_order(barrier_hit_weights(lv, cv, [1, 2], [97.0_dp, 96.5_dp], eligible)), &
                   1e-13_dp, 1e-16_dp)
      call bridge_case()

      bt = new_brc_terms(['A', 'B'], [100.0_dp, 50.0_dp], [70.0_dp, 35.0_dp], 1.0_dp, 1.0_dp, 'USD')
      bs%asof = 't0'
      bs%touch = TOUCH_CLEAR
      bc%mc = lsv_mc_config_t(paths=20000, seed=3, steps_per_year=252)
      bc%groups_per_block = 2500
      bc%max_refinement = 0
      bv = value_brc(bt, bs, model, 0.05_dp, 0.97_dp, 'USD', bc)
      call compare_mc('brc_mc', [bv%value, bv%standard_error, bv%expected_loss, bv%loss_error], 0, 1.0_dp)
      call compare('brc_mc_bounds', [bv%hit_probability, bv%loss_bounds], 0.15_dp, 0.01_dp)
      past = new_brc_terms(['A', 'B'], [100.0_dp, 50.0_dp], [70.0_dp, 35.0_dp], -0.1_dp, 0.2_dp, 'USD')
      bs%touch = TOUCH_HIT
      bs%has_final_levels = .true.
      bs%final_levels = [80.0_dp, 45.0_dp]
      bv = value_brc(past, bs, model, 0.05_dp, 0.99_dp, 'USD')
      call compare('brc_fixed', [bv%value, bv%redemption_pv, bv%coupon_pv, bv%expected_loss, bv%hit_probability], &
                   1e-14_dp, 1e-15_dp)
   end subroutine products_cases

   !> LogSV affine expansion with the stiff BDF solver and the semi-analytic fixed point
   subroutine solver_cases()
      type(logsv_params_t) :: p
      complex(dp), allocatable :: phi(:), z(:), a1(:, :), lm(:)
      character(len=4), parameter :: names(2) = [character(len=4) :: 'base', 'btc']
      character(len=8), parameter :: orders(2) = [character(len=8) :: 'first', 'second']
      logical :: ok
      integer :: k, o
      phi = get_phi_grid(.true., 41, 0.1_dp)
      allocate (z(size(phi)))
      z = (0.0_dp, 0.0_dp)
      do k = 1, 2
         p = logsv_sets(trim(names(k)))
         do o = 1, 2
            call compute_logsv_a_mgf_grid(0.7_dp, phi, z, z, p%sigma0, p%theta, p%kappa1, p%kappa2, p%beta, p%volvol, &
                                          a1, lm, expansion_order=o, is_stiff_solver=.true., ok=ok)
            call compare('solver_bdf_'//trim(names(k))//'_'//trim(orders(o)), [real(lm, dp), aimag(lm)], 1e-9_dp, 1e-11_dp)
            if (k == 1) then
               call compute_logsv_a_mgf_grid(0.7_dp, phi, z, z, p%sigma0, p%theta, p%kappa1, p%kappa2, p%beta, &
                                             p%volvol, a1, lm, expansion_order=o, is_analytic=.true., ok=ok)
               call compare('solver_analytic_'//trim(names(k))//'_'//trim(orders(o)), [real(lm, dp), aimag(lm)], &
                            1e-10_dp, 1e-12_dp)
            end if
         end do
         call compare('solver_chain_bdf_'//trim(names(k)), flatten(logsv_chain_pricer(p, uni, is_stiff_solver=.true.)), &
                      1e-8_dp, 1e-11_dp)
         if (k == 1) call compare('solver_chain_analytic_'//trim(names(k)), &
                                  flatten(logsv_chain_pricer(p, uni, is_analytic=.true.)), 1e-9_dp, 1e-12_dp)
      end do
   end subroutine solver_cases

   !> LSV projection, fixed point and parametric calibration, Dupire, market pipeline, sparse local vol
   subroutine fitter_cases()
      type(grid1d_t) :: x, y, xg, xp
      type(tensor_grid2d_t) :: g, grid, gp
      type(lsv_projection_config_t) :: cfg
      type(conditional_moment_result_t) :: mom
      type(leverage_update_result_t) :: upd
      type(logsv_params_t) :: params, pp
      type(local_vol_surface_t) :: local, loc, loc2
      type(lsv_projector_t) :: projector
      type(lsv_projection_result_t) :: proj
      type(lsv_fixed_point_calibrator_t) :: fpc
      type(lsv_fixed_point_result_t) :: fp
      type(call_surface_t) :: cs
      type(dupire_recoverer_t) :: rec
      type(dupire_result_t) :: res
      type(local_vol_surface_t) :: lvs
      type(implied_vol_target_t) :: tgt, tgt2
      type(lsv_parametric_calibrator_t) :: pc
      type(lsv_parametric_result_t) :: fit
      type(option_chain_t) :: chain, sl_chain
      type(lsv_option_chain_adapter_t) :: adapter
      type(lsv_calibration_input_t) :: inp
      type(lsv_market_pipeline_t) :: pipe
      type(lsv_market_pipeline_result_t) :: run
      type(sparse_local_vol_fit_t) :: sl
      type(vec_t), allocatable :: k(:), bid(:), ask(:)
      type(cvec_t), allocatable :: ty(:)
      real(dp), allocatable :: dens(:, :), target(:), v(:), calls(:, :), fk(:), times(:), strikes(:), fwds(:), dfs(:)
      real(dp), allocatable :: mc_ref(:), mc_got(:), ref(:)
      real(dp) :: vols(2), worst
      real(dp), parameter :: mny1(5) = [1.15_dp, 0.87_dp, 1.0_dp, 0.95_dp, 1.05_dp], mny2(4) = [0.85_dp, 1.10_dp, 0.97_dp, &
                                                                                                    1.03_dp]
      real(dp), parameter :: mny3(6) = [1.13_dp, 1.0_dp, 0.94_dp, 0.89_dp, 1.06_dp, 1.18_dp]
      logical :: found
      integer :: i, j, n
      x = grid1d_concentrated(-0.9_dp, 0.9_dp, 41, 0.0_dp, 0.12_dp)
      y = new_grid1d([0.0_dp, 0.1_dp, 0.15_dp, 0.2_dp, 0.25_dp, 0.3_dp, 0.5_dp])
      g = new_tensor_grid2d(x, y)
      allocate (dens(41, 7))
      do j = 1, 7
         dens(:, j) = exp(-0.5_dp*(x%nodes/0.2_dp)**2 - 0.5_dp*((y%nodes(j) - 0.2_dp)/0.07_dp)**2)
      end do
      dens(39:41, :) = dens(39:41, :)*1e-20_dp
      dens = dens/g%integrate(dens)
      cfg%damping = 0.7_dp
      mom = project_conditional_variance(g, dens, cfg)
      call compare('fit_moments', [mom%marginal, pack(mom%conditional_second_moment, .not. mom%invalid_moment_mask), &
                   merge(1.0_dp, 0.0_dp, mom%invalid_moment_mask)], 1e-12_dp, 1e-300_dp)
      target = 0.22_dp + 0.05_dp*tanh(-x%nodes)
      upd = recover_leverage_slice(target, mom, [(1.1_dp, i = 1, 41)], cfg, 1.05_dp)
      call compare('fit_leverage', [upd%effective_second_moment, upd%bounded_leverage, upd%accepted_leverage, &
                   merge(1.0_dp, 0.0_dp, upd%capped_mask)], 1e-12_dp, 1e-15_dp)

      xg = grid1d_concentrated(-0.9_dp, 0.9_dp, 81, 0.0_dp, 0.12_dp)
      grid = new_tensor_grid2d(xg, grid1d_concentrated(0.0_dp, 0.8_dp, 41, 0.2_dp, 0.05_dp))
      params = logsv_params(sigma0=0.2_dp, theta=0.2_dp, beta=-0.3_dp, volvol=0.4_dp, kappa1=2.0_dp, kappa2=2.0_dp)
      local = new_local_vol_surface([0.1_dp, 0.2_dp], xg, transpose(reshape([0.24_dp - 0.05_dp*tanh(2.0_dp*xg%nodes), &
                                    0.25_dp - 0.04_dp*tanh(2.0_dp*xg%nodes)], [81, 2])))
      projector%grid = grid
      proj = projector%project(params, local, [16])
      v = [c_order(proj%model%surface%values)]
      do i = 1, size(proj%repricing)
         v = [v, proj%repricing(i)%model_prices]
      end do
      do i = 1, size(proj%repricing)
         v = [v, proj%repricing(i)%target_prices]
      end do
      call compare('fit_projector', v, 1e-8_dp, 1e-10_dp)
      projector%config%collocation = COLLOCATION_MIDPOINT
      proj = projector%project(params, local, [16])
      call compare('fit_projector_mid', c_order(proj%model%surface%values), 1e-8_dp, 1e-10_dp)
      fpc%grid = grid
      fpc%config%maximum_iterations = 30
      fp = fpc%calibrate(params, local, [16])
      call compare('fit_fixed_point', [c_order(fp%model%surface%values), &
                   (real(size(fp%slices(i)%iterations), dp), i = 1, size(fp%slices))], 1e-8_dp, 1e-10_dp)

      times = [0.1_dp, 0.2_dp, 0.35_dp, 0.5_dp]
      strikes = [70.0_dp, 80.0_dp, 90.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 110.0_dp, 120.0_dp, 135.0_dp]
      fwds = [100.0_dp, 100.5_dp, 101.0_dp, 101.5_dp]
      dfs = [0.995_dp, 0.99_dp, 0.982_dp, 0.975_dp]
      fk = [85.0_dp, 90.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 110.0_dp, 115.0_dp]
      allocate (calls(4, 7))
      do i = 1, 4
         calls(i, :) = bsm_slice_prices(times(i), 100.0_dp, fk, [(0.22_dp, j = 1, 7)], [('C ', j = 1, 7)], 1.0_dp)
      end do
      cs = new_call_surface(times, fk, calls, [100.0_dp], [1.0_dp])
      res = rec%continuous(cs, dupire_repair_policy_t(1e-8_dp, 9.0_dp))
      call compare('dupire_flat', [c_order(res%raw_local_variance), merge(1.0_dp, 0.0_dp, [c_order_l(res%valid_mask)])], &
                   1e-9_dp, 1e-12_dp)
      lvs = res%to_local_vol_surface()
      call compare('dupire_flat_buckets', c_order(lvs%values), 1e-9_dp, 1e-11_dp)
      deallocate (calls)
      allocate (calls(4, 9))
      do i = 1, 4
         calls(i, :) = bsm_slice_prices(times(i), fwds(i), strikes, 0.24_dp - 0.08_dp*log(strikes/fwds(i)), &
                                        [('C ', j = 1, 9)], dfs(i))
      end do
      cs = new_call_surface(times, strikes, calls, fwds, dfs)
      res = rec%continuous(cs, dupire_repair_policy_t(0.01_dp, 0.2_dp))
      call compare('dupire_skew', [c_order(res%local_variance), merge(1.0_dp, 0.0_dp, [c_order_l(res%repaired_mask)])], &
                   1e-9_dp, 1e-12_dp)
      lvs = res%to_local_vol_surface()
      call compare('dupire_skew_buckets', c_order(lvs%values), 1e-8_dp, 1e-10_dp)
      lvs = res%to_local_vol_surface(historical_endpoints=.true.)
      call compare('dupire_skew_hist', c_order(lvs%values), 1e-9_dp, 1e-12_dp)
      res = rec%jump_adjusted(cs, fixed_log_forward_jump_t(0.3_dp, -0.1_dp), dupire_repair_policy_t(0.01_dp, 0.2_dp))
      call compare('dupire_jump', [c_order(res%jump_values), c_order(res%local_variance)], 1e-9_dp, 1e-12_dp)
      lvs = res%to_local_vol_surface()
      call compare('dupire_jump_buckets', c_order(lvs%values), 1e-8_dp, 1e-10_dp)

      xp = grid1d_concentrated(-0.9_dp, 0.9_dp, 101, 0.0_dp, 0.12_dp)
      gp = new_tensor_grid2d(xp, new_grid1d([0.1_dp, 0.15_dp, 0.2_dp, 0.25_dp, 0.3_dp]))
      pp = logsv_params(sigma0=0.2_dp, theta=0.2_dp, beta=0.0_dp, volvol=0.0_dp)
      vols = [0.2_dp, sqrt((0.2_dp**2 + 0.26_dp**2)/2.0_dp)]
      tgt = new_implied_vol_target([0.1_dp, 0.2_dp], [94.0_dp, 100.0_dp, 106.0_dp], spread(vols, 2, 3), 100.0_dp, 0.97_dp)
      call compare('fit_target_calls', c_order(tgt%target_calls), 1e-12_dp, 1e-12_dp)
      call compare('fit_weights', [calibration_weights(WEIGHTING_VEGA_NORMALIZED, 0.2_dp, 100.0_dp, tgt%strikes, &
                   [0.2_dp, 0.21_dp, 0.23_dp]), calibration_weights(WEIGHTING_LEGACY_ATM, 0.2_dp, 100.0_dp, tgt%strikes, &
                   [0.2_dp, 0.21_dp, 0.23_dp])], 1e-13_dp, 1e-15_dp)
      loc = new_local_vol_surface(tgt%times, xp, transpose(reshape([(0.2_dp, i = 1, 101), (0.26_dp, i = 1, 101)], [101, 2])))
      pc%grid = gp
      pc%config%family = LV_FLAT
      fit = pc%calibrate(pp, tgt, loc, [40, 60], reshape([0.8_dp, 0.9_dp], [2, 1]))
      v = [real(dp) ::]
      do i = 1, 2
         v = [v, fit%slices(i)%final_evaluation%model_implied_volatilities]
      end do
      call compare('fit_parametric_flat', [c_order(fit%parameter_values()), v], 2e-4_dp, 2e-5_dp)
      tgt2 = new_implied_vol_target([0.15_dp], [(0.88_dp + 0.04_dp*i, i = 0, 6)], &
                                    reshape([0.25_dp, 0.235_dp, 0.222_dp, 0.21_dp, 0.202_dp, 0.197_dp, 0.195_dp], [1, 7]))
      loc2 = new_local_vol_surface(tgt2%times, new_grid1d(log(tgt2%strikes)), &
                                   reshape([0.25_dp, 0.235_dp, 0.222_dp, 0.21_dp, 0.202_dp, 0.197_dp, 0.195_dp], [1, 7]))
      pc%config%family = LV_SKEW
      fit = pc%calibrate(pp, tgt2, loc2, [40])
      call compare('fit_parametric_skew', [fit%slices(1)%prefit_parameters, c_order(fit%parameter_values()), &
                   fit%slices(1)%final_evaluation%model_implied_volatilities], 2e-3_dp, 2e-5_dp)

      allocate (k(3), ty(3), bid(3), ask(3))
      k(1)%v = 79.0_dp*mny1; k(2)%v = 104.0_dp*mny2; k(3)%v = 131.0_dp*mny3
      ty(1)%v = merge('P ', 'C ', mny1 < 1.0_dp); ty(2)%v = merge('P ', 'C ', mny2 < 1.0_dp)
      ty(3)%v = merge('P ', 'C ', mny3 < 1.0_dp)
      do i = 1, 3
         bid(i)%v = [(0.17_dp, j = 1, size(k(i)%v))]
         ask(i)%v = [(0.23_dp, j = 1, size(k(i)%v))]
      end do
      chain = new_option_chain([0.1_dp, 0.2_dp, 0.35_dp], [79.0_dp, 104.0_dp, 131.0_dp], k, ty, &
                               ids=['front', 'next ', 'last '], discfactors=[0.99_dp, 0.96_dp, 0.92_dp], bid_ivs=bid, ask_ivs=ask)
      adapter = new_lsv_option_chain_adapter(chain)
      inp = adapter%build_calibration_input(grid_size=7)
      call compare('fit_market', [inp%log_moneyness, c_order(inp%target%implied_volatilities), &
                   c_order(inp%target%target_calls)], 1e-13_dp, 1e-14_dp)
      pipe%calibrator%grid = new_tensor_grid2d(grid1d_concentrated(-1.0_dp, 1.0_dp, 101, 0.0_dp, 0.12_dp), &
                                               new_grid1d([0.10_dp, 0.15_dp, 0.20_dp, 0.25_dp, 0.30_dp]))
      pipe%calibrator%config%family = LV_FLAT
      pipe%pde_pricer%grid = new_tensor_grid2d(grid1d_concentrated(-1.1_dp, 1.1_dp, 151, 0.0_dp, 0.12_dp), &
                                               new_grid1d([0.10_dp, 0.15_dp, 0.20_dp, 0.25_dp, 0.30_dp]))
      pipe%pde_pricer%has_grid = .true.
      pipe%pde_pricer%steps_per_interval = [24, 36, 48]
      pipe%mc_config = lsv_mc_config_t(paths=16384, steps_per_year=144, seed=71)
      run = pipe%run(chain, pp, grid_size=7, repair_policy=dupire_repair_policy_t(0.03_dp, 0.038_dp), &
                     calibration_steps_per_interval=[18, 24, 32])
      v = [c_order(run%prefit_local_volatility%values), c_order(run%calibration%parameter_values())]
      do i = 1, 3
         v = [v, run%original(i)%pde_prices]
      end do
      do i = 1, 3
         v = [v, run%normalized(i)%pde_implied_vols]
      end do
      v = [v, run%acceptance%dupire_repaired_fraction, run%acceptance%pde_target_iv_rmse, &
           run%acceptance%market_spread_coverage]
      call compare('fit_pipeline', v, 2e-4_dp, 2e-5_dp)
      call get_ref('fit_pipeline_mc', ref, found)
      if (found) then
         mc_got = [real(dp) ::]
         do i = 1, 3
            mc_got = [mc_got, run%original(i)%mc_prices]
         end do
         n = size(mc_got)
         v = [real(dp) ::]
         do i = 1, 3
            v = [v, run%original(i)%mc_standard_errors]
         end do
         worst = maxval(abs(mc_got - ref(1:n))/sqrt(v**2 + ref(n + 1:2*n)**2 + 1e-30_dp))
         if (worst < 4.5_dp) then
            n_pass = n_pass + 1
            write (*, '(a,t52,a,f6.2)') 'PASS fit_pipeline_mc', 'max z ', worst
         else
            n_fail = n_fail + 1
            write (*, '(a,t52,a,f6.2)') 'FAIL fit_pipeline_mc', 'max z ', worst
         end if
      end if
      sl_chain = new_option_chain([180.0_dp/365.0_dp], [1.0_dp], [vec_t([0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])], &
                                  [cvec_t(['P ', 'P ', 'C ', 'C ', 'C '])], ids=['6M'], discfactors=[0.98_dp], &
                                  mid_ivs=[vec_t([0.25_dp, 0.235_dp, 0.22_dp, 0.212_dp, 0.204_dp])])
      sl = fit_sparse_local_vol(sl_chain, 1.0_dp)
      call compare('fit_sparse', [sl%surface%values(1, :), sl%residual_iv_bp, sl%refined_iv_bp, &
                   sl%time_grid(size(sl%time_grid) - 1:)], 1e-5_dp, 2e-3_dp)
   end subroutine fitter_cases

   !> numpy RandomState(seed).standard_normal((rows, cols)) in C order
   function rs_normals(seed, rows, cols) result(z)
      integer, intent(in) :: seed, rows, cols
      real(dp) :: z(rows, cols)
      type(rng_t) :: rng
      integer :: i, j
      call rng%seed(seed)
      do i = 1, rows
         do j = 1, cols
            z(i, j) = rng%normal()
         end do
      end do
   end function rs_normals

   !> rough LogSV: classical PDE, history solver, multilevel, kernels and split-step simulation
   subroutine rough_cases()
      type(rough_logsv_params_t) :: prm, rp, lin, cvol, cparams
      type(rough_kernel_t) :: kern, comparison
      type(history_prep_t) :: prep, prep0
      type(rough_logsv_pricer_t) :: pricer
      type(rough_mc_config_t) :: cfg
      type(discrete_pde_control_t) :: control
      type(option_chain_t) :: chain, mc_chain, rchain
      type(rough_pricing_result_t) :: res
      type(rough_summary_t) :: summ
      type(split_step_paths_t) :: paths
      type(vec_t) :: grids(2)
      type(vec_t), allocatable :: pr(:), se(:)
      real(dp), allocatable :: x(:), w(:), out(:, :, :), v(:), u(:), cw(:), means(:), ls(:), vol(:, :), qv(:)
      real(dp), allocatable :: xe(:), we(:), tg(:, :), mt(:, :), e1v(:), g(:), ref(:), init(:, :)
      complex(dp), allocatable :: tr(:, :)
      real(dp) :: low, err, e1, e2, lv(2, 4, 3), sm(4, 3), fw(4, 2), worst, z0(36, 8), z1(36, 8), zz0(36, 400), zz1(36, 400)
      real(dp) :: tmp(1, 1)
      logical :: ok, found
      integer :: n, i, j, k, q
      integer, parameter :: days(2) = [7, 30], expiry(6) = [1, 1, 1, 2, 2, 2]
      real(dp), parameter :: strikes(6) = [0.95_dp, 1.0_dp, 1.05_dp, 0.9_dp, 1.0_dp, 1.1_dp]
      logical, parameter :: calls(6) = [.false., .true., .true., .false., .true., .true.]
      integer, parameter :: ns(2) = [9, 64]
      real(dp), parameter :: pk(3) = [0.9_dp, 1.0_dp, 1.1_dp]
      logical, parameter :: pc(3) = [.false., .true., .true.]
      character(len=2), parameter :: nkeys(2) = ['9 ', '64']
      do k = 1, 2
         call gauss_legendre(ns(k), x, w)
         call compare('rough_legendre_'//trim(nkeys(k)), [x, w], 1e-14_dp, 5e-15_dp)
      end do
      prm = rough_logsv_params_t(0.4_dp, 0.35_dp, 2.0_dp, 2.5_dp, 0.2_dp, 0.9_dp, 0.5_dp)
      do k = 1, 2
         tr = classical_transforms(classical_from_params(prm), cmplx(0.5_dp, -[0.0_dp, 0.7_dp, 3.0_dp, 11.0_dp], dp), &
                                   [7, 30], 20, 3.0_dp, 4, gauge=(k == 2))
         if (k == 1) then
            call compare('rough_transforms_direct', [c_order(real(tr, dp)), c_order(aimag(tr))], 1e-12_dp, 1e-14_dp)
         else
            call compare('rough_transforms_gauge', [c_order(real(tr, dp)), c_order(aimag(tr))], 1e-12_dp, 1e-14_dp)
         end if
      end do
      chain = new_option_chain([7.0_dp, 30.0_dp]/365.0_dp, [100.0_dp, 101.0_dp], [vec_t([95.0_dp, 100.0_dp, 105.0_dp]), &
                               vec_t([90.0_dp, 101.0_dp, 112.0_dp])], [cvec_t(['P ', 'C ', 'C ']), cvec_t(['P ', 'C ', 'C '])], &
                               discfactors=[0.999_dp, 0.995_dp])
      pricer%pde_config = classical_pde_config_t(subdivisions=20, halfwidth=3.0_dp, steps_per_day=4, degree=64, cutoff=64.0_dp)
      call compare('rough_pde_prices', flatten(pricer%price_chain(chain, prm)), 5e-11_dp, 1e-12_dp)
      cvol = rough_logsv_params_t(0.3_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.3_dp)
      call compare('rough_const_prices', flatten(pricer%price_chain(chain, cvol)), 1e-13_dp, 1e-13_dp)

      rp = rough_logsv_params_t(0.4_dp, 0.35_dp, 2.0_dp, 2.5_dp, 0.2_dp, 0.9_dp, 0.3_dp)
      kern = new_rough_kernel([0.5_dp, 8.0_dp, 120.0_dp], [0.6_dp, 0.5_dp, 0.4_dp], 0.3_dp)
      prep = prepare_history(rp, kern, 1.0_dp/(365.0_dp*8))
      block
         real(dp), allocatable :: ev(:), vec(:, :)
         call symmetric_eigen(prep%reward, ev, vec)
         call compare('rough_prep', [abs(prep%r), prep%lam, abs(prep%qstar), prep%sigma_bar, prep%decay, &
                      sort_abs(ev)], 1e-11_dp, 1e-14_dp)
      end block
      call simulate_history(prep, rs_normals(5, 240, 6), [56, 240], out, low)
      v = [real(dp) ::]
      do i = 1, 3
         v = [v, c_order(out(i, :, :))]
      end do
      call compare('rough_history', [v, low], 1e-12_dp, 1e-15_dp)
      v = [real(dp) ::]
      do q = 1, 3
         v = [v, c_order(conditional_payoffs(out(1, :, :), out(2, :, :), rp%rho(), pk(q), pc(q)))]
      end do
      call compare('rough_payoffs', [v, c_order(raw_forward(out(1, :, :), out(2, :, :), rp%rho()))], 1e-11_dp, 1e-14_dp)
      lin = rough_logsv_params_t(0.4_dp, 0.35_dp, 2.0_dp, 0.0_dp, 0.2_dp, 0.9_dp, 0.3_dp)
      prep0 = prepare_history(lin, kern, 1.0_dp/(365.0_dp*8), tilt=0.0_dp)
      call compare('rough_moments', c_order(exact_linear_discrete_moments(prep0, [8, 56, 240])), 1e-12_dp, 1e-15_dp)
      call compare('rough_bridge', c_order(brownian_bridge(rs_normals(9, 3, 16))), 1e-14_dp, 1e-15_dp)
      block
         real(dp) :: a(24), b(12), c(8)
         a = reshape(rs_normals(3, 1, 24), [24])*0.01_dp
         b = reshape(rs_normals(4, 1, 12), [12])*0.001_dp
         c = 1.0_dp + reshape(rs_normals(6, 1, 8), [8])*0.0005_dp
         do i = 1, 2
            do j = 1, 4
               lv(i, j, :) = a((i - 1)*12 + (j - 1)*3 + 1:(i - 1)*12 + j*3)
            end do
         end do
         sm = transpose(reshape(b, [3, 4]))
         fw = transpose(reshape(c, [2, 4]))
      end block
      summ = summarize_replicates(lv, sm, fw, [0.0001_dp, 0.0_dp, 0.0002_dp])
      call compare('rough_summary', [summ%price, summ%standard_error, summ%price_halfwidth, summ%time_halfwidth, &
                   summ%smoothing_halfwidth, summ%raw_forward, summ%raw_forward_halfwidth], 1e-12_dp, 1e-15_dp)

      ! multilevel prices: compare with Python within the combined halfwidths
      cparams = prm
      call classical_contour(64, 64.0_dp, u, cw)
      tr = classical_transforms(classical_from_params(cparams), cmplx(0.5_dp, -u, dp), [7, 30], 20, 3.0_dp, 4)
      allocate (means(6))
      do q = 1, 6
         v = classical_calls(u, cw, tr(expiry(q), :), strikes(q:q))
         means(q) = v(1) - merge(0.0_dp, 1.0_dp - strikes(q), calls(q))
      end do
      call compare('rough_control_means', means, 1e-11_dp, 1e-13_dp)
      control%params = cparams
      control%days = days
      control%expiry_indices = expiry
      control%strikes_over_forward = strikes
      control%is_call = calls
      control%means = means
      control%allowance = [(0.002_dp, i = 1, 6)]
      allocate (control%validation_errors(6, 2))
      control%validation_errors = 0.0_dp
      control%steps_per_day = 16
      cfg%grids = [32, 64]
      cfg%pairs = [64, 32]
      cfg%replicates = 4
      cfg%raw_pairs = 32
      cfg%chunk_pairs = 32
      cfg%entropy = [20261118, 3101]
      comparison = new_rough_kernel([0.6_dp, 9.0_dp, 110.0_dp], [0.6_dp, 0.5_dp, 0.4_dp], 0.3_dp)
      mc_chain = new_option_chain([7.0_dp, 30.0_dp]/365.0_dp, [1.0_dp, 1.0_dp], [vec_t(strikes(1:3)), vec_t(strikes(4:6))], &
                                  [cvec_t(['P ', 'C ', 'C ']), cvec_t(['P ', 'C ', 'C '])])
      pricer%has_kernel = .true.
      pricer%kernel = kern
      pricer%comparison_kernel = comparison
      pricer%mc_config = cfg
      pricer%has_control = .true.
      pricer%control = control
      res = pricer%price_chain_result(mc_chain, rp)
      call get_ref('rough_multilevel', ref, found)
      if (found) then
         worst = maxval(abs(res%summary%price - ref(1:6))/(res%summary%price_halfwidth + ref(7:12)))
         if (worst <= 1.0_dp) then
            n_pass = n_pass + 1
            write (*, '(a,t52,a,f6.2)') 'PASS rough_multilevel', 'CI multiple ', worst
         else
            n_fail = n_fail + 1
            write (*, '(a,t52,a,f6.2)') 'FAIL rough_multilevel', 'CI multiple ', worst
         end if
      end if

      ! kernel tools
      allocate (g(6))
      call error_l2(0.2_dp, [0.7_dp, 9.0_dp, 140.0_dp], [0.5_dp, 0.45_dp, 0.6_dp], 1.0_dp, err, g)
      call compare('rough_error_l2', [err, g], 1e-12_dp, 1e-14_dp)
      deallocate (g); allocate (g(3))
      call error_l2_optimal_weights(0.2_dp, 1.0_dp, [0.7_dp, 9.0_dp, 140.0_dp], err, e1v, g)
      call compare('rough_error_opt', [err, g, e1v], 1e-10_dp, 1e-13_dp)
      deallocate (g); allocate (g(1))
      call error_l2_optimal_weights(0.2_dp, 1.0_dp, [2.0_dp], err, e1v, g)
      call compare('rough_error_opt1', [err, g, e1v], 1e-12_dp, 1e-14_dp)
      call european_rule(0.1_dp, 2, 1.0_dp, xe, we)
      call compare('rough_european_0.1_2', [xe, we], 2e-3_dp, 1e-6_dp)
      ! the H=0.3 three-node rule ends on a bound reached along L-BFGS-B's own iterates:
      ! require an L2 error within 20% of Python's rule instead of matching nodes
      call european_rule(0.3_dp, 3, 1.0_dp, xe, we)
      call get_ref('rough_european_0.3_3', ref, found)
      if (found) then
         deallocate (g); allocate (g(3))
         call error_l2_optimal_weights(0.3_dp, 1.0_dp, xe, e1, e1v, g)
         call error_l2_optimal_weights(0.3_dp, 1.0_dp, ref(1:3), e2, e1v, g)
         if (e1 <= 1.2_dp*e2) then
            n_pass = n_pass + 1
            write (*, '(a,t52,a,f6.3)') 'PASS rough_european_0.3_3', 'L2 error ratio ', e1/e2
         else
            n_fail = n_fail + 1
            write (*, '(a,t52,a,f6.3)') 'FAIL rough_european_0.3_3', 'L2 error ratio ', e1/e2
         end if
      end if
      tg = fractional_moment_targets(0.2_dp, 0.5_dp, 0.5_dp, 2.0_dp, 0.5_dp, [0.25_dp, 1.0_dp], 200)
      call compare('rough_fractional_targets', c_order(tg), 1e-11_dp, 1e-14_dp)
      call markov_moment_targets([0.7_dp, 9.0_dp, 140.0_dp], [0.5_dp, 0.45_dp, 0.6_dp], 0.5_dp, 0.5_dp, 2.0_dp, 0.5_dp, &
                                 [0.25_dp, 1.0_dp], mt, ok)
      call compare('rough_markov_targets', c_order(mt), 1e-11_dp, 1e-14_dp)
      call kernel_mass_errors([0.7_dp, 9.0_dp, 140.0_dp], [0.5_dp, 0.45_dp, 0.6_dp], 0.2_dp, 1.0_dp, e1, e2)
      call compare('rough_mass_errors', [e1, e2, max_time_step(1.5_dp, 0.8_dp), max_weight_sum(0.8_dp, 1.0_dp/365.0_dp)], &
                   1e-12_dp, 1e-14_dp)

      ! split-step simulation
      block
         type(rng_t) :: rz
         call rz%seed(12)
         do i = 1, 36
            do j = 1, 8
               z0(i, j) = rz%normal()
            end do
         end do
         do i = 1, 36
            do j = 1, 8
               z1(i, j) = rz%normal()
            end do
         end do
      end block
      allocate (init(3, 8))
      do j = 1, 8
         init(:, j) = 0.4_dp/1.5_dp
      end do
      paths = simulate_split_step([0.5_dp, 8.0_dp, 120.0_dp], [0.6_dp, 0.5_dp, 0.4_dp], [(0.4_dp/1.5_dp, i = 1, 3)], &
                                  0.35_dp, 2.0_dp, 2.5_dp, 0.0_dp, init, 0.2_dp/hypot(0.2_dp, 0.9_dp), hypot(0.2_dp, 0.9_dp), &
                                  [(0.1_dp*i/36.0_dp, i = 0, 36)], z0, z1)
      call compare('rough_split', [paths%log_spot, paths%qvar, paths%jump, c_order(paths%factors), &
                   real(paths%n_fallback, dp), real(paths%n_floor, dp)], 1e-11_dp, 1e-13_dp)
      call log_spot_full_combined([0.5_dp, 8.0_dp, 120.0_dp], [0.6_dp, 0.5_dp, 0.4_dp], [(0.4_dp/1.5_dp, i = 1, 3)], &
                                  0.35_dp, 2.0_dp, 2.5_dp, 0.0_dp, init, 0.2_dp/hypot(0.2_dp, 0.9_dp), hypot(0.2_dp, 0.9_dp), &
                                  [(0.1_dp*i/36.0_dp, i = 0, 36)], z0, z1, ls, vol, qv)
      call compare('rough_combined', [ls, qv, c_order(vol)], 1e-11_dp, 1e-13_dp)
      call compare('rough_drift3', c_order(drift_ode_solve3([0.5_dp, 8.0_dp, 120.0_dp], [(0.4_dp/1.5_dp, i = 1, 3)], &
                   0.35_dp, 2.0_dp, 2.5_dp, init*1.1_dp, [0.6_dp, 0.5_dp, 0.4_dp], 0.01_dp)), 1e-12_dp, 1e-14_dp)
      rchain = new_option_chain([0.05_dp, 0.1_dp], [100.0_dp, 100.0_dp], [vec_t([95.0_dp, 100.0_dp, 105.0_dp]), &
                                vec_t([90.0_dp, 100.0_dp, 110.0_dp])], [cvec_t(['P ', 'C ', 'C ']), cvec_t(['P ', 'C ', 'C '])], &
                                discfactors=[1.0_dp, 0.999_dp])
      zz0 = rs_normals(21, 36, 400)
      zz1 = rs_normals(22, 36, 400)
      grids(1)%v = [(0.05_dp*i/18.0_dp, i = 0, 18)]
      grids(2)%v = [(0.1_dp*i/36.0_dp, i = 0, 36)]
      call rough_logsv_mc_chain_pricer_split_step(rchain, zz0, zz1, 0.4_dp, 0.35_dp, 2.0_dp, 2.5_dp, 0.2_dp, 0.9_dp, &
                                                  [0.6_dp, 0.5_dp, 0.4_dp], [0.5_dp, 8.0_dp, 120.0_dp], grids, pr, se)
      call compare('rough_split_chain', [flatten(pr), flatten(se)], 1e-10_dp, 1e-12_dp)
      call rough_logsv_mc_chain_pricer_fixed_randoms(rchain, zz0, zz1, 0.4_dp, 0.35_dp, 2.0_dp, 2.5_dp, 0.2_dp, 0.9_dp, &
                                                     [0.6_dp, 0.5_dp, 0.4_dp], [0.5_dp, 8.0_dp, 120.0_dp], grids, pr, se)
      call compare('rough_fixed_chain', [flatten(pr), flatten(se)], 1e-10_dp, 1e-12_dp)
   end subroutine rough_cases

   !> C-order flattening of a rank-3 array
   function c_order3(a) result(v)
      real(dp), intent(in) :: a(:, :, :)
      real(dp) :: v(size(a))
      integer :: i, j, k, n
      n = 0
      do i = 1, size(a, 1)
         do j = 1, size(a, 2)
            do k = 1, size(a, 3)
               n = n + 1
               v(n) = a(i, j, k)
            end do
         end do
      end do
   end function c_order3

   !> the documented three-factor Nelson-Siegel example (RDR Table 2 base scenario)
   type(mf_rate_logsv_params_t) function rates_model(beta_scale, q) result(p)
      real(dp), intent(in) :: beta_scale
      real(dp), intent(in), optional :: q
      real(dp), parameter :: times(5) = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp]
      real(dp), parameter :: corr(3, 3) = reshape([1.0_dp, 0.99_dp, 0.97_dp, 0.99_dp, 1.0_dp, 0.98_dp, 0.97_dp, 0.98_dp, &
                                                   1.0_dp], [3, 3])
      p = new_mf_rate_logsv_params(1.0_dp, 1.0_dp, 0.25_dp, 0.5_dp, &
                                   term_structure_from_vec(times, beta_scale*[0.2_dp, 0.2_dp, 0.2_dp]), &
                                   term_structure_from_scalar(times, 0.2_dp), reshape([0.01_dp, 0.01_dp, 0.01_dp], [1, 3]), &
                                   corr, nelson_siegel(0.55_dp, [2.0_dp, 5.0_dp, 10.0_dp]), 'USD', 'BY_YIELD', q)
   end function rates_model

   !> forward swap rates of the initial curve at the expiry for the 2y, 5y and 10y tenors
   function rates_forwards(p, expiry) result(f)
      type(mf_rate_logsv_params_t), intent(in) :: p
      real(dp), intent(in) :: expiry
      real(dp) :: f(3), v0(1), z1(1, 3), z2(1, 8)
      real(dp), parameter :: tenors(3) = [2.0_dp, 5.0_dp, 10.0_dp]
      integer :: i
      z1 = 0.0_dp
      z2 = 0.0_dp
      do i = 1, 3
         call p%basis%swap_rate(expiry, default_swap_term_structure(expiry, tenors(i)), z1, z2, 'USD', v0)
         f(i) = v0(1)
      end do
   end function rates_forwards

   !> factor HJM rates: curves, normal and SABR vols, bases, measure transforms, affine
   !> expansion, convexity, DE pricers and Monte Carlo
   subroutine rates_cases()
      real(dp), parameter :: ts(4) = [0.0_dp, 1.0_dp, 2.0_dp, 5.0_dp], pts(5) = [0.0_dp, 0.5_dp, 2.0_dp, 4.0_dp, 6.0_dp]
      real(dp), parameter :: sched(5) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 6.0_dp]
      real(dp), parameter :: strikes(7) = [0.02_dp, 0.03_dp, 0.039_dp, 0.04_dp, 0.041_dp, 0.05_dp, 0.06_dp]
      real(dp), parameter :: dfts(4) = [0.0_dp, 0.5_dp, 3.0_dp, 10.0_dp]
      character(len=6), parameter :: ccys(3) = ['USD   ', 'JPY   ', 'USD_NS']
      real(dp), parameter :: nf(7) = [0.04_dp, 0.04_dp, 0.04_dp, 0.04_dp, 0.04_dp, 0.04_dp, 0.04_dp]
      real(dp), parameter :: nt(7) = [1.0_dp, 1.0_dp, 0.5_dp, 2.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]
      real(dp), parameter :: nk(7) = [0.04_dp, 0.03_dp, 0.05_dp, 0.05_dp, 0.03_dp, 0.07_dp, 0.02_dp]
      real(dp), parameter :: np_(7) = [0.006_dp, 0.0125_dp, 0.0021_dp, 0.0155_dp, 0.0035_dp, 1e-12_dp, 0.005_dp]
      character(len=1), parameter :: no(7) = ['C', 'C', 'C', 'P', 'P', 'C', 'C']
      real(dp), parameter :: sts(3) = [0.0_dp, 1.0_dp, 3.0_dp], tens(3) = [2.0_dp, 5.0_dp, 10.0_dp]
      type(mf_rate_logsv_params_t) :: prm, pp, pq, pd
      type(rate_logsv_params_t) :: sp
      type(hjm_basis_t) :: bs
      type(sabr_params_t) :: sb
      type(vec_t), allocatable :: pr(:), vols(:), ks(:), mp(:), mv(:), mu(:), md(:)
      real(dp), allocatable :: v(:), a(:, :), k0(:), k1(:), k2(:), be(:, :), vv(:), sw(:), eta(:, :), tg(:), mids(:)
      real(dp), allocatable :: x(:, :), y(:, :), bpx(:), bpy(:), v1(:, :), b1(:), b2(:), d1(:, :), d2(:, :), h1v(:), h2v(:)
      real(dp), allocatable :: h0v(:), a1(:), dl(:), t0v(:), t1v(:), t2v(:), bv(:), vvv(:), prices(:), ivols(:)
      real(dp), allocatable :: xs(:, :, :), ys(:, :, :), is(:, :), ss(:, :), x1(:, :), y1(:, :), i1(:, :), s1(:, :)
      complex(dp), allocatable :: at(:, :), lm(:), mm(:, :, :), ll(:, :), hh(:)
      real(dp) :: times(5), mcov(3, 3), fw(3), h1, h2, h0, fut, ct, pt, p0, sv
      type(rng_t) :: rs
      integer :: i, j, k, m, und, ord, stf
      character(len=40) :: key
      character(len=8), parameter :: und_names(2) = ['SWAP    ', 'FUTURES ']
      character(len=8), parameter :: ord_names(2) = ['FIRST   ', 'SECOND  ']

      ! rate_core and rate_evaluate
      call compare('rates_bracket', [(real(rate_bracket(ts, pts(i)) - 1, dp), i = 1, 5)], 1e-15_dp, 1e-15_dp)
      call compare('rates_pw_const', [(pw_const(ts, [0.1_dp, 0.2_dp, 0.3_dp], pts(i), .false., 1), i = 1, 5), &
                   pw_const(ts, [0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp], 0.0_dp, .true., 0), &
                   pw_const(ts, [0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp], 1.5_dp, .true., 0), &
                   pw_const(ts, [0.1_dp, 0.2_dp, 0.3_dp, 0.4_dp], 6.0_dp, .true., 0)], 1e-15_dp, 1e-15_dp)
      call compare('rates_swap_schedule', [default_swap_term_structure(2.0_dp, 5.0_dp), &
                   default_swap_term_structure(0.25_dp, 2.5_dp)], 1e-15_dp, 1e-15_dp)
      call compare('rates_df_fast', [((df_fast(dfts(i), trim(ccys(j))), i = 1, 4), j = 1, 3)], 1e-14_dp, 1e-15_dp)
      call compare('rates_ttms_grid', generate_ttms_grid([0.5_dp, 2.0_dp]), 1e-15_dp, 1e-15_dp)
      call compare('rates_curve', [curve_swap_rate('USD', 0.5_dp, [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]), &
                   curve_libor_rate('JPY', 1.0_dp, 0.25_dp), rate_g(0.1_dp, 0.5_dp, 3.0_dp)], 1e-13_dp, 1e-15_dp)
      call compare('rates_hw', [(hw_bond(0.5_dp, 3.0_dp, 0.01_dp, 0.002_dp, m), m = 0, 4), &
                   (hw_annuity(0.5_dp, sched, 0.01_dp, 0.002_dp, m), m = 0, 2), &
                   hw_swap_rate(0.5_dp, sched, 0.01_dp, 0.002_dp), hw_libor_rate(0.5_dp, 1.0_dp, 1.25_dp, 0.01_dp, 0.002_dp)], &
                   1e-12_dp, 1e-15_dp)

      ! normal implied vols and the SABR-type expansion
      ! a price below intrinsic value has no implied vol (NaN, compared as -1)
      v = [(normal_implied_vol(nf(i), nt(i), nk(i), np_(i), optiontype=no(i)), i = 1, 7)]
      where (v /= v) v = -1.0_dp
      call compare('rates_normal_ivols', v, 1e-12_dp, 1e-15_dp)
      call compare('rates_normal_price', [normal_price(0.04_dp, 0.03_dp, 1.5_dp, 0.011_dp, 'C'), &
                   normal_price(0.04_dp, 0.05_dp, 1.5_dp, 0.011_dp, 'C'), normal_price(0.04_dp, 0.035_dp, 1.5_dp, 0.011_dp, 'P')], &
                   1e-13_dp, 1e-16_dp)
      v = [real(dp) ::]
      do i = 0, 2
         sv = 0.5_dp*i
         v = [v, calc_logsv_ivols(strikes, 0.04_dp, 1.5_dp, merge(0.012_dp, 0.05_dp, i == 0), -0.3_dp, 0.6_dp, sv, 0.01_dp), &
              calc_logsv_ivols(strikes, 0.04_dp, 1.5_dp, 0.011_dp, 0.2_dp, 0.4_dp, sv, 0.01_dp, .true.)]
      end do
      call compare('rates_sabr_ivols', v, 1e-12_dp, 1e-15_dp)
      call compare('rates_sabr_alpha', [sabr_get_alpha(0.04_dp, 1.5_dp, 0.011_dp, 0.0_dp, 0.2_dp, 0.4_dp, 0.01_dp), &
                   sabr_get_alpha(0.04_dp, 1.5_dp, 0.011_dp, 0.3_dp, 0.2_dp, 0.4_dp, 0.01_dp), &
                   sabr_get_alpha(0.04_dp, 1.5_dp, 0.011_dp, 0.7_dp, 0.2_dp, 0.4_dp, 0.01_dp), &
                   sabr_get_alpha(0.04_dp, 1.5_dp, 0.011_dp, 1.0_dp, 0.2_dp, 0.4_dp, 0.01_dp)], 1e-12_dp, 1e-15_dp)
      mids = calc_logsv_ivols(strikes, 0.04_dp, 1.0_dp, 0.012_dp, -0.25_dp, 0.5_dp, 0.0_dp, 0.0_dp)
      sb = logsv_parab_fit(strikes, mids, 0.04_dp, 0.0_dp, 0.0_dp)
      call compare('rates_sabr_parab', [sb%alpha, sb%total_vol, sb%rho], 1e-11_dp, 1e-14_dp)
      sb = fit_logsv_ivols(strikes, mids, 0.04_dp, 0.0_dp, 0.0_dp, 1.0_dp)
      call compare('rates_sabr_fit', [sb%alpha, sb%total_vol, sb%rho], 2e-5_dp, 1e-9_dp)
      call compare('rates_sabr_deltas', get_delta_at_strikes(strikes, 0.04_dp, 1.0_dp, 0.012_dp, -0.25_dp, 0.5_dp, 0.0_dp, &
                   0.0_dp, ['P', 'P', 'P', 'C', 'C', 'C', 'C']), 1e-12_dp, 1e-15_dp)
      call compare('rates_sabr_strikes', infer_strikes_from_deltas([-0.25_dp, -0.1_dp, 0.1_dp, 0.25_dp, 0.5_dp], 0.04_dp, &
                   0.25_dp, 0.01_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.0_dp), 1e-9_dp, 1e-12_dp)

      ! bases
      mcov = reshape([1.0_dp, 0.3_dp, -0.2_dp, 0.3_dp, 0.8_dp, 0.1_dp, -0.2_dp, 0.1_dp, 0.5_dp], [3, 3])*1e-4_dp
      do k = 1, 2
         if (k == 1) then
            bs = nelson_siegel(0.55_dp, [2.0_dp, 5.0_dp, 10.0_dp])
            key = 'rates_basis_ns'
         else
            bs = cheyette_pend(0.2_dp, 0.3_dp, [2.0_dp, 5.0_dp, 10.0_dp])
            key = 'rates_basis_pend'
         end if
         call bs%bond_coeffs(3.5_dp, bpx, bpy)
         call compare(trim(key), [bpx, bpy, bs%get_basis(1.3_dp), bs%get_aux_basis(1.3_dp), c_order(bs%generating_matrix()), &
                      c_order(bs%aux_generating_matrix()), c_order(bs%matrix_b()), bs%calc_omega(mcov)], 1e-13_dp, 1e-15_dp)
         call rs%seed(3)
         allocate (x(4, 3), y(4, bs%nb_aux_factors()))
         do i = 1, 4
            do j = 1, 3
               x(i, j) = rs%normal()*0.01_dp
            end do
         end do
         do i = 1, 4
            do j = 1, size(y, 2)
               y(i, j) = abs(rs%normal())*1e-4_dp
            end do
         end do
         sw = default_swap_term_structure(1.0_dp, 4.0_dp)
         allocate (bv(4), v1(4, 3))
         call bs%swap_rate(1.0_dp, sw, x, y, 'USD', bv, v1)
         call compare(trim(key)//'_state', [bs%bond(0.5_dp, 2.5_dp, x, y, 'USD'), c_order(bs%bond_grad(0.5_dp, 2.5_dp, x, y, 'USD')), &
                      bs%annuity(1.0_dp, sw, x, y, 'USD'), bv, c_order(v1), bs%libor_rate(0.5_dp, 1.0_dp, 1.25_dp, x, y, 'USD')], &
                      1e-13_dp, 1e-15_dp)
         deallocate (x, y, bv, v1)
      end do
      bs = cheyette1d(0.03_dp)
      call bs%bond_coeffs(3.5_dp, bpx, bpy)
      call compare('rates_basis_cheyette', [bpx, bpy, bs%bond(0.5_dp, 2.5_dp, reshape([0.01_dp, -0.02_dp], [2, 1]), &
                   reshape([0.001_dp, 0.002_dp], [2, 1]), 'USD')], 1e-13_dp, 1e-15_dp)

      ! multi-factor parameters
      prm = rates_model(1.0_dp)
      call compare('rates_mf_derived', [c_order(prm%c(1, :, :)), c_order(prm%m(1, :, :)), prm%omega(1, :)], 1e-12_dp, 1e-18_dp)
      tg = generate_ttms_grid([2.0_dp])
      call prm%transform_qa_params(2.0_dp, 5.0_dp, tg, a, k0, k1, k2, be, vv, sw)
      call compare('rates_mf_qa', [c_order(a), k0, k1, k2, c_order(be), vv, sw], 1e-9_dp, 1e-13_dp)
      v = [real(dp) ::]
      do i = 1, 4
         select case (i)
         case (1); pp = rates_model(-4.0_dp)
         case (2); pp = rates_model(-2.0_dp)
         case (3); pp = rates_model(1.0_dp)
         case (4); pp = rates_model(4.0_dp)
         end select
         do j = 1, 3
            call pp%transform_qa_params(2.0_dp, tens(j), tg, a, k0, k1, k2, be, vv, sw)
            v = [v, minval(k2)]
         end do
      end do
      call compare('rates_mf_kappa2', v, 1e-9_dp, 1e-13_dp)
      call prm%transform_qt_params(1.0_dp, 1.0_dp, 1.25_dp, generate_ttms_grid([1.0_dp]), a, eta, k0, k1, k2, be, vv)
      call compare('rates_mf_qt', [c_order(a), c_order(eta), k0, k1, k2], 1e-12_dp, 1e-16_dp)
      call compare('rates_mf_checks', [merge(1.0_dp, 0.0_dp, prm%check_qa_kappa2(2.0_dp, 5.0_dp)), &
                   merge(1.0_dp, 0.0_dp, prm%check_qt_kappa2(1.0_dp))], 1e-15_dp, 1e-15_dp)

      ! single-factor parameters
      sp%sigma0 = 1.0_dp; sp%theta = 1.0_dp; sp%kappa1 = 0.3_dp; sp%kappa2 = 0.4_dp
      sp%alpha%ts = sts; sp%alpha%xs = reshape([0.009_dp, 0.011_dp], [2, 1])
      sp%b%ts = sts; sp%b%xs = reshape([0.0_dp, 0.0_dp], [2, 1])
      sp%beta%ts = sts; sp%beta%xs = reshape([0.2_dp, -0.1_dp], [2, 1])
      sp%volvol%ts = sts; sp%volvol%xs = reshape([0.3_dp, 0.25_dp], [2, 1])
      sp%basis = cheyette1d(0.03_dp)
      sp%term = 3.0_dp
      tg = generate_ttms_grid([1.5_dp])
      call sp%transform_qa_params(1.5_dp, 3.0_dp, tg, t0v, k0, k1, k2, bv, vvv, sw)
      call compare('rates_sf_qa', [t0v, k0, k1, k2, bv, vvv], 1e-9_dp, 1e-13_dp)
      call sp%transform_qt_params(1.5_dp, 1.5_dp, 1.75_dp, tg, t0v, dl, k0, k1, k2, bv, vvv)
      call compare('rates_sf_qt', [t0v, dl, k0, k1, k2], 1e-12_dp, 1e-16_dp)

      ! affine expansion
      times = [(0.25_dp*i/4.0_dp, i = 0, 4)]
      do und = 1, 2
         do ord = 1, 2
            do stf = 0, 1
               call compute_rate_mgf_grid(0.25_dp, [(0.0_dp, 0.0_dp), (-0.5_dp, 0.7_dp), (-0.5_dp, 6.0_dp)], 0.2_dp, 0.25_dp, &
                                          times, reshape([0.01_dp + 0.004_dp*times, 0.02_dp - 0.01_dp*times**2], [5, 2]), &
                                          0.015_dp + 0.01_dp*times, 0.1_dp*times, 3.0_dp + times, [(8.0_dp, i = 1, 5)], &
                                          reshape([-0.2_dp + times, 0.1_dp + 0.0_dp*times], [5, 2]), 0.3_dp - 0.2_dp*times, &
                                          [(0.001_dp, i = 1, 5)], ord, und, stf == 1, at, lm)
               write (key, '(a,a,a,a,a,i1)') 'rates_mgf_', trim(und_names(und)), '_', trim(ord_names(ord)), '_', stf
               call compare(trim(key), [c_order(real(at, dp)), c_order(aimag(at)), real(lm, dp), aimag(lm)], 1e-9_dp, 1e-13_dp)
            end do
         end do
      end do
      call rate_quadratic_terms(0.2_dp, [0.01_dp, 0.02_dp], 0.015_dp, 0.1_dp, 3.0_dp, 8.0_dp, [-0.2_dp, 0.1_dp], 0.3_dp, &
                                0.001_dp, (-0.5_dp, 0.7_dp), UNDERLYING_FUTURES, RATE_ORDER_SECOND, mm, ll, hh)
      call compare('rates_quadratic', [c_order3(real(mm, dp)), c_order(real(ll, dp)), c_order(aimag(ll)), real(hh, dp), &
                   aimag(hh)], 1e-14_dp, 1e-17_dp)

      ! futures convexity and futures rates
      v = [real(dp) ::]
      do i = 1, 3
         call futures_conv_adj(1.5_dp, prm, 0.25_dp, 0.25_dp, merge(SETTLE_SOFR, SETTLE_EURODOLLAR, i == 3), &
                               merge(RATE_ORDER_FIRST, RATE_ORDER_ZERO, i == 2), b1, b2, h1, h2, h0)
         v = [v, b1, b2, h1, h2, h0]
      end do
      call compare('rates_conv_adj', v, 1e-9_dp, 1e-14_dp)
      call calc_futures_rate('USD', prm, [0.001_dp, -0.002_dp, 0.0005_dp], [(1e-5_dp, i = 1, 8)], 1.1_dp, 0.0_dp, 1.0_dp, &
                             1.25_dp, 0.25_dp, SETTLE_EURODOLLAR, RATE_ORDER_FIRST, fut, ct, pt, p0)
      call compare('rates_futures_rate', [fut, ct, pt, p0], 1e-10_dp, 1e-14_dp)
      call futures_conv_adj_dense(1.0_dp, prm, 0.0_dp, 0.25_dp, SETTLE_EURODOLLAR, RATE_ORDER_ZERO, &
                                  generate_ttms_grid([1.0_dp]), d1, d2, h1v, h2v, h0v)
      call compare('rates_conv_dense', [c_order(d1), c_order(d2), h1v, h0v], 1e-9_dp, 1e-14_dp)

      ! double-exponential swaption and futures-option smiles
      do k = 1, 2
         pp = rates_model(merge(1.0_dp, -2.0_dp, k == 1))
         fw = rates_forwards(pp, 2.0_dp)
         allocate (ks(3))
         do i = 1, 3
            ks(i)%v = fw(i) + linspace(-0.015_dp, 0.015_dp, 7)
         end do
         call logsv_chain_de_pricer_swap(pp, generate_ttms_grid([2.0_dp]), 2.0_dp, fw, ks, pr, vols, order=RATE_ORDER_FIRST)
         call compare(trim(merge('rates_de_swaption_1.0 ', 'rates_de_swaption_-2.0', k == 1)), [flatten(pr), flatten(vols)], &
                      1e-8_dp, 1e-12_dp)
         deallocate (ks)
      end do
      pp = rates_model(1.0_dp)
      fw = rates_forwards(pp, 2.0_dp)
      allocate (ks(3))
      do i = 1, 3
         ks(i)%v = fw(i) + linspace(-0.01_dp, 0.01_dp, 3)
      end do
      call logsv_chain_de_pricer_swap(pp, generate_ttms_grid([2.0_dp]), 2.0_dp, fw, ks, pr, vols, order=RATE_ORDER_SECOND, &
                                      stiff=.true.)
      call compare('rates_de_swaption_second_bdf', [flatten(pr), flatten(vols)], 1e-8_dp, 1e-12_dp)
      deallocate (ks)
      do stf = 0, 1
         pq = rates_model(1.0_dp, 1.0_dp)
         call logsv_chain_de_pricer_futures(pq, generate_ttms_grid([1.0_dp]), 1.0_dp, 0.045_dp, &
                                            0.045_dp + [-0.01_dp, 0.0_dp, 0.01_dp], prices, ivols, order=RATE_ORDER_FIRST, &
                                            stiff=stf == 1)
         write (key, '(a,i1)') 'rates_de_futures_', stf
         call compare(trim(key), [prices, ivols], 1e-8_dp, 1e-12_dp)
      end do

      ! Monte Carlo
      fw = rates_forwards(prm, 2.0_dp)
      allocate (ks(2))
      ks(1)%v = fw(1) + [-0.005_dp, 0.0_dp, 0.005_dp]
      ks(2)%v = fw(2) + [-0.005_dp, 0.0_dp, 0.005_dp]
      call calc_mc_vols(prm, 1.0_dp, [2.0_dp, 5.0_dp], fw(1:2), ks, ['P', 'C', 'C'], 300, mp, mv, mu, md)
      call compare('rates_mc_vols', [flatten(mp), flatten(mv), flatten(mu), flatten(md)], 1e-9_dp, 1e-13_dp)
      deallocate (ks)
      allocate (x(50, 3), y(50, 8))
      x = 0.0_dp
      y = 0.0_dp
      call simulate_logsv_mf(prm, [0.5_dp], x, y, [(0.0_dp, i = 1, 50)], [(1.0_dp, i = 1, 50)], 50, xs, ys, is, ss, &
                             MEASURE_ANNUITY, 7, ts_sw=default_swap_term_structure(0.5_dp, 2.0_dp))
      call compare('rates_mc_mf_ANNUITY', [c_order(xs(:, :, 1)), c_order(ys(:, :, 1)), is(:, 1), ss(:, 1)], 1e-9_dp, 1e-14_dp)
      call simulate_logsv_mf(prm, [0.5_dp], x, y, [(0.0_dp, i = 1, 50)], [(1.0_dp, i = 1, 50)], 50, xs, ys, is, ss, &
                             MEASURE_FORWARD, 7, t_fwd=1.5_dp)
      call compare('rates_mc_mf_FORWARD', [c_order(xs(:, :, 1)), c_order(ys(:, :, 1)), is(:, 1), ss(:, 1)], 1e-9_dp, 1e-14_dp)
      deallocate (x, y)
      pd = new_mf_rate_logsv_params(1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
                                    term_structure_from_vec([0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp], [0.0_dp, 0.0_dp, 0.0_dp]), &
                                    term_structure_from_scalar([0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp], 0.0_dp), &
                                    reshape([0.01_dp, 0.009_dp, 0.008_dp], [1, 3]), &
                                    reshape([1.0_dp, 0.9_dp, 0.8_dp, 0.9_dp, 1.0_dp, 0.9_dp, 0.8_dp, 0.9_dp, 1.0_dp], [3, 3]), &
                                    nelson_siegel(0.55_dp, [2.0_dp, 5.0_dp, 10.0_dp]), 'USD', 'BY_YIELD')
      allocate (x(20, 3), y(20, 8))
      x = 0.0_dp
      y = 0.0_dp
      call simulate_logsv_mf(pd, [0.3_dp], x, y, [(0.0_dp, i = 1, 20)], [(1.0_dp, i = 1, 20)], 20, xs, ys, is, ss, &
                             MEASURE_RISK_NEUTRAL, 3, bxs=[0.2_dp, 0.1_dp, 0.05_dp])
      call compare('rates_mc_mf_dln', [c_order(xs(:, :, 1)), c_order(ys(:, :, 1)), is(:, 1)], 1e-9_dp, 1e-14_dp)
      deallocate (x, y)
      call compare('rates_mc_futures', simulate_logsv_futures_mf(0.5_dp, 1.0_dp, 1.0_dp, 0.25_dp, 0.5_dp, prm%ts, prm%c, &
                   prm%beta%xs, prm%volvol%xs(:, 1), prm%basis, 0.5_dp, 0.75_dp, 'USD', 40, seed=5), 1e-10_dp, 1e-14_dp)
      call simulate_logsv_x_vol([0.5_dp], [(0.0_dp, i = 1, 30)], [(0.0_dp, i = 1, 30)], [(0.0_dp, i = 1, 30)], &
                                [(1.0_dp, i = 1, 30)], 1.0_dp, 0.3_dp, 0.4_dp, sts, [0.009_dp, 0.011_dp], [0.0_dp, 0.1_dp], &
                                [0.2_dp, -0.1_dp], [0.3_dp, 0.25_dp], cheyette1d(0.03_dp), &
                                default_swap_term_structure(0.5_dp, 2.0_dp), 'USD', 30, x1, y1, i1, s1, seed=11)
      call compare('rates_mc_cheyette', [x1(:, 1), y1(:, 1), i1(:, 1), s1(:, 1)], 1e-10_dp, 1e-15_dp)
      call simulate_logsv_x_vol([0.5_dp], [(0.0_dp, i = 1, 30)], [(0.0_dp, i = 1, 30)], [(0.0_dp, i = 1, 30)], &
                                [(0.04_dp, i = 1, 30)], 1.0_dp, 0.3_dp, 0.0_dp, sts, [0.05_dp, 0.06_dp, 0.06_dp], &
                                [0.0_dp, 0.1_dp, 0.1_dp], [0.2_dp, -0.1_dp, 0.0_dp], [0.3_dp, 0.25_dp, 0.25_dp], &
                                cheyette1d(0.03_dp), default_swap_term_structure(0.5_dp, 2.0_dp), 'USD', 30, x1, y1, i1, s1, &
                                is_heston=.true., is_annuity_measure=.true., seed=11)
      call compare('rates_mc_heston', [x1(:, 1), y1(:, 1), i1(:, 1)], 1e-10_dp, 1e-15_dp)
   end subroutine rates_cases

   !> flatten a (tenor, expiry) cube of slices tenor-major
   function cube_flat(v) result(f)
      type(vec_t), intent(in) :: v(:, :)
      real(dp), allocatable :: f(:)
      integer :: i, j
      allocate (f(0))
      do i = 1, size(v, 1)
         do j = 1, size(v, 2)
            f = [f, v(i, j)%v]
         end do
      end do
   end function cube_flat

   !> swaption and futures-option chains, chain pricers and the fixed Monte Carlo helpers
   subroutine rate_chain_cases()
      real(dp), parameter :: tenors(3) = [2.0_dp, 5.0_dp, 10.0_dp], ttms(2) = [1.0_dp, 2.0_dp]
      real(dp), parameter :: sts(3) = [0.0_dp, 1.0_dp, 3.0_dp]
      type(sw_option_chain_t) :: ch, mf, r1, r2, sl, cube
      type(fut_option_chain_t) :: fc, ff, fc2, rr, fut
      type(mf_rate_logsv_params_t) :: prm, pq
      type(vec_t) :: ks(3, 2), bid(3, 2), ask(3, 2), prices(3, 2), fks(2), ivc(2), coi(2), poi(2), kc(3, 1), bc(3, 1), ac(3, 1)
      type(vec_t), allocatable :: vols(:), pr(:), sd(:), kk(:)
      real(dp) :: fw(3, 2), fwc(3, 1), d(5), z1(1, 3), z2(1, 8), v0(1)
      real(dp), allocatable :: v(:), fv(:), pv(:), sv(:), xs(:, :)
      integer :: i, j
      fw = reshape([0.040_dp, 0.042_dp, 0.044_dp, 0.041_dp, 0.043_dp, 0.045_dp], [3, 2])
      do i = 1, 3
         do j = 1, 2
            ks(i, j)%v = fw(i, j) + linspace(-0.01_dp, 0.01_dp, 5)
            bid(i, j)%v = 0.009_dp + 0.001_dp*(i - 1) + 0.0005_dp*(j - 1) + 0.02_dp*(ks(i, j)%v - fw(i, j))**2*100
            ask(i, j)%v = bid(i, j)%v + 0.0004_dp
            prices(i, j)%v = max(0.004_dp + 0.001_dp*(i - 1) + 0.002_dp*(j - 1) - &
                                 0.3_dp*(ks(i, j)%v - fw(i, j))*merge(1.0_dp, 0.0_dp, ks(i, j)%v > fw(i, j)) + &
                                 0.2_dp*(fw(i, j) - ks(i, j)%v)*merge(1.0_dp, 0.0_dp, ks(i, j)%v <= fw(i, j)), 1e-4_dp)
         end do
      end do
      ch = new_sw_option_chain('USD', ttms, tenors, ['1y', '2y'], ['2y ', '5y ', '10y'], fw, ks, bid, ask)
      mf = create_swaption_chain_mf('USD', tenors, ['2y ', '5y ', '10y'], ttms, ['1y', '2y'], fw, ks, bid, 'T')
      call compare('chains_sw_mf', [c_order(mf%forwards), cube_flat(mf%strikes)], 1e-13_dp, 1e-15_dp)
      r1 = ch%reduce_strikes(1)
      call compare('chains_sw_reduce_strikes', [cube_flat(r1%strikes), cube_flat(r1%ask_ivs)], 1e-15_dp, 1e-17_dp)
      r2 = ch%reduce_ttms(['2y'])
      r2 = r2%reduce_tenors(['5y ', '10y'])
      call compare('chains_sw_reduce', [r2%ttms, r2%tenors, c_order(r2%forwards), cube_flat(r2%strikes)], 1e-15_dp, 1e-17_dp)
      call compare('chains_sw_atm', c_order(ch%atm_vols()), 1e-13_dp, 1e-16_dp)
      call compare('chains_sw_vegas', [cube_flat(ch%vegas()), cube_flat(ch%vegas(.true.))], 1e-12_dp, 1e-15_dp)
      v = cube_flat(ch%model_ivols(prices))
      where (v /= v) v = -1.0_dp
      call compare('chains_sw_model_ivols', v, 1e-10_dp, 1e-13_dp)
      sl = ch%slices_as_chain(['2y'])
      call compare('chains_sw_slices', [sl%ttms, c_order(sl%forwards)], 1e-15_dp, 1e-17_dp)
      call compare('chains_pc_delta', remap_to_pc_delta([-0.9_dp, -0.75_dp, -0.5_dp, -0.25_dp, -0.1_dp]), 1e-15_dp, 1e-17_dp)

      fks(1)%v = [0.03_dp, 0.035_dp, 0.04_dp, 0.045_dp, 0.05_dp]
      fks(2)%v = [0.031_dp, 0.036_dp, 0.041_dp, 0.046_dp, 0.051_dp]
      ivc(1)%v = [0.012_dp, 0.011_dp, 0.010_dp, 0.0105_dp, 0.0112_dp]
      ivc(2)%v = [0.013_dp, 0.012_dp, 0.0115_dp, 0.0118_dp, 0.0124_dp]
      coi(1)%v = [10.0_dp, 50.0_dp, 80.0_dp, 30.0_dp, 5.0_dp]
      coi(2)%v = [20.0_dp, 40.0_dp, 90.0_dp, 60.0_dp, 1.0_dp]
      poi(1)%v = [30.0_dp, 20.0_dp, 10.0_dp, 5.0_dp, 1.0_dp]
      poi(2)%v = [5.0_dp, 3.0_dp, 7.0_dp, 2.0_dp, 4.0_dp]
      fc = new_fut_option_chain('USD', [0.5_dp, 1.0_dp], [0.04_dp, 0.041_dp], fks, ['6m', '1y'], ivc, ivc, call_oi=coi, &
                                put_oi=poi)
      ff = fc%filter_by_oi(3, .true.)
      call compare('chains_fut_filter', [ff%strikes(1)%v, ff%strikes(2)%v, ff%ivs_call(1)%v, ff%ivs_call(2)%v], &
                   1e-15_dp, 1e-17_dp)
      kk = fc%vegas()
      call compare('chains_fut_vegas', [kk(1)%v, kk(2)%v], 1e-12_dp, 1e-15_dp)
      fc2 = new_fut_option_chain('USD', [0.5_dp, 1.0_dp], [0.04_dp, 0.041_dp], fks, ['6m', '1y'], ivc, ivc)
      rr = fc2%reduce_ttms(['1y'])
      call compare('chains_fut_reduce', [rr%ttms, rr%forwards, rr%strikes(1)%v], 1e-15_dp, 1e-17_dp)

      ! chain pricers
      prm = rates_model(1.0_dp)
      z1 = 0.0_dp
      z2 = 0.0_dp
      do i = 1, 3
         call prm%basis%swap_rate(2.0_dp, default_swap_term_structure(2.0_dp, tenors(i)), z1, z2, 'USD', v0)
         fwc(i, 1) = v0(1)
         kc(i, 1)%v = v0(1) + [-0.01_dp, 0.0_dp, 0.01_dp]
         bc(i, 1)%v = [0.009_dp, 0.009_dp, 0.009_dp]
         ac(i, 1)%v = [0.011_dp, 0.011_dp, 0.011_dp]
      end do
      cube = new_sw_option_chain('USD', [2.0_dp], tenors, ['2y'], ['2y ', '5y ', '10y'], fwc, kc, bc, ac)
      call rate_logsv_price_chain(cube, prm, generate_ttms_grid([2.0_dp]), 1, vols)
      call compare('chains_sw_pricer', flatten(vols), 1e-8_dp, 1e-12_dp)
      pq = rates_model(1.0_dp, 1.0_dp)
      fks(1)%v = [0.035_dp, 0.045_dp, 0.055_dp]
      ivc(1)%v = [0.01_dp, 0.01_dp, 0.01_dp]
      fut = new_fut_option_chain('USD', [1.0_dp], [0.045_dp], fks(1:1), ['1y'], ivc(1:1), ivc(1:1))
      call rate_fut_logsv_price_chain(fut, pq, generate_ttms_grid([1.0_dp]), 1, fv)
      call compare('chains_fut_pricer', fv, 1e-8_dp, 1e-12_dp)

      ! fixed Monte Carlo helpers
      call compare('chains_swap_approx', simulate_logsv_swap_approx_terminal(0.5_dp, 1.0_dp, 1.0_dp, 0.3_dp, 0.4_dp, sts, &
                   [0.009_dp, 0.011_dp, 0.012_dp], [0.2_dp, -0.1_dp, 0.0_dp], [0.3_dp, 0.25_dp, 0.25_dp], 3.0_dp, 40, seed=9), &
                   1e-11_dp, 1e-15_dp)
      if (allocated(kk)) deallocate (kk)
      allocate (kk(2))
      kk(1)%v = [0.035_dp, 0.04_dp, 0.045_dp]
      kk(2)%v = [0.035_dp, 0.04_dp, 0.045_dp]
      call rate_logsv_mc_chain_pricer(1.0_dp, 1.0_dp, 0.3_dp, 0.4_dp, sts, [0.009_dp, 0.011_dp], [0.0_dp, 0.1_dp], [0.2_dp, -0.1_dp], &
                                 [0.3_dp, 0.25_dp], [0.5_dp, 1.0_dp], kk, ['P', 'C', 'C'], 3.0_dp, cheyette1d(0.03_dp), 'USD', &
                                 60, pr, sd, seed=4)
      call compare('chains_mc_chain_exact', [flatten(pr), flatten(sd)], 1e-10_dp, 1e-15_dp)
      call rate_logsv_mc_chain_pricer(1.0_dp, 1.0_dp, 0.3_dp, 0.4_dp, sts, [0.009_dp, 0.011_dp, 0.012_dp], [0.0_dp, 0.0_dp, 0.0_dp], &
                                 [0.2_dp, -0.1_dp, 0.0_dp], [0.3_dp, 0.25_dp, 0.25_dp], [0.5_dp, 1.0_dp], kk, ['P', 'C', 'C'], &
                                 3.0_dp, cheyette1d(0.03_dp), 'USD', 60, pr, sd, is_approx_dynamics=.true., seed=4)
      call compare('chains_mc_chain_approx', [flatten(pr), flatten(sd)], 1e-10_dp, 1e-15_dp)
      allocate (pv(3), sv(3))
      xs = reshape([reshape(rs_normals(2, 1, 20), [20])*0.01_dp, abs(reshape(rs_normals(3, 1, 20), [20]))*1e-4_dp, &
                    reshape(rs_normals(4, 1, 20), [20])*0.02_dp], [20, 3])
      call rate_compute_mc_vars_payoff(1.0_dp, xs(:, 1), xs(:, 2), xs(:, 3), default_swap_term_structure(1.0_dp, 3.0_dp), &
                                  [0.03_dp, 0.04_dp, 0.05_dp], ['P', 'C', 'C'], pv, sv, .true.)
      call compare('chains_mc_vars_payoff', [pv, sv], 1e-12_dp, 1e-16_dp)
      call compare('chains_futures_mf2', simulate_logsv_futures_mf2(prm, 0.5_dp, 0.5_dp, 0.75_dp, 30, seed=6), 1e-9_dp, 1e-14_dp)
      call compare('chains_futures_mf2_f0', simulate_logsv_futures_mf2(prm, 0.5_dp, 0.5_dp, 0.75_dp, 30, f0=0.05_dp, seed=6), &
                   1e-9_dp, 1e-14_dp)
      if (.false.) d = 0.0_dp
   end subroutine rate_chain_cases

   !> NaN -> -1, as the generator writes missing values
   elemental function nan_m1(x) result(y)
      real(dp), intent(in) :: x
      real(dp) :: y
      y = merge(-1.0_dp, x, is_nan(x))
   end function nan_m1

   !> reference values used as inputs; empty when absent
   function ref_input(key) result(vals)
      character(len=*), intent(in) :: key
      real(dp), allocatable :: vals(:)
      logical :: found
      call get_ref(key, vals, found)
      if (.not. found) allocate (vals(0))
   end function ref_input

   subroutine check_true(key, ok)
      character(len=*), intent(in) :: key
      logical, intent(in) :: ok
      if (ok) then
         n_pass = n_pass + 1
         write (*, '(a,a)') 'PASS ', key
      else
         n_fail = n_fail + 1
         write (*, '(a,a)') 'FAIL ', key
      end if
   end subroutine check_true

   subroutine estimation_cases()
      character(len=*), parameter :: hfk(4) = [character(len=5) :: 'open', 'high', 'low', 'close']
      character(len=*), parameter :: wf_keys(6) = [character(len=16) :: 'est_wf_mean', 'est_wf_pers', &
                                                  'est_wf_ewma_w80', 'est_wf_har', 'est_wf_har_w100', 'est_wf_nnls']
      integer, parameter :: wf_case(6) = [1, 2, 3, 4, 4, 5], wf_window(6) = [0, 0, 80, 0, 100, 0]
      integer, parameter :: models(5) = [VF_EXPANDING_MEAN, VF_PERSISTENCE, VF_EWMA, VF_HAR, VF_POOLED_OHLC_NNLS]
      character(len=*), parameter :: fit_keys(5) = [character(len=4) :: 'mean', 'pers', 'ewma', 'har', 'nnls']
      real(dp), allocatable :: o(:), hi(:), lo(:), c(:), v4(:, :), vols(:), fvol(:, :), fvar(:, :), adj(:), pv(:)
      real(dp), allocatable :: tvol(:), tvar(:), pred(:), pvar(:), pvol(:), x(:), hb(:, :), hc(:, :)
      real(dp), allocatable :: tgt(:), feats(:, :)
      character(len=vol_name_len), allocatable :: vnames(:), fnv(:), fnr(:), two(:)
      integer, allocatable :: labels(:), db(:), dc(:)
      type(vol_forecast_config_t) :: cfg(5)
      type(vol_forecast_fit_t) :: fit
      type(vol_forecast_result_t) :: res(6)
      type(vol_forecast_evaluation_t) :: ev
      type(vol_forecast_comparison_t) :: cp
      type(forecast_horizon_t) :: h5
      real(dp) :: af(14)
      integer :: i, j, k, n
      logical :: known
      o = ref_input('est_in_open')
      if (size(o) == 0) then
         n_skip = n_skip + 1
         write (*, '(a)') 'SKIP estimation'
         return
      end if
      hi = ref_input('est_in_high')
      lo = ref_input('est_in_low')
      c = ref_input('est_in_close')
      n = size(o)
      v4 = estimate_ohlc_variances(o, hi, lo, c, names=vnames)
      call compare('est_ohlc_variances', nan_m1(reshape(v4, [size(v4)])), 1e-13_dp, 1e-18_dp)
      call check_true('est_ohlc_names', all(vnames == [character(len=vol_name_len) :: 'parkinson', 'garman_klass', &
                                                      'rogers_satchell', 'close_to_close']))
      x = reshape(estimate_ohlc_variances(o(:1), hi(:1), lo(:1), c(:1)), [4])
      call compare('est_ohlc_short', nan_m1(x), 0.0_dp, 1e-15_dp)

      ! intraday bars aggregated per date
      allocate (hb(48, 4), hc(64, 4))
      do k = 1, 4
         hb(:, k) = ref_input('est_hf_b_'//trim(hfk(k)))
         hc(:, k) = ref_input('est_hf_c_'//trim(hfk(k)))
      end do
      db = nint(ref_input('est_hf_b_bardates'))
      dc = nint(ref_input('est_hf_c_bardates'))
      call estimate_hf_ohlc_vol(hb(:, 1), hb(:, 2), hb(:, 3), hb(:, 4), vols, labels, dates=db)
      call compare('est_hf_b', nan_m1(vols), 1e-13_dp, 1e-16_dp)
      call compare('est_hf_b_dates', real(labels, dp), 0.0_dp, 0.5_dp)
      call estimate_hf_ohlc_vol(hb(:, 1), hb(:, 2), hb(:, 3), hb(:, 4), vols, labels, OHLC_GARMAN_KLASS, 100.0_dp, db)
      call compare('est_hf_gk', nan_m1(vols), 1e-13_dp, 1e-16_dp)
      call estimate_hf_ohlc_vol(hc(:, 1), hc(:, 2), hc(:, 3), hc(:, 4), vols, labels, OHLC_ROGERS_SATCHELL, &
                                2016.0_dp, dc, aggregate=.false., exclude_weekends=.true.)
      call compare('est_hf_rs_noagg', nan_m1(vols), 1e-13_dp, 1e-16_dp)
      call estimate_hf_ohlc_vol(hc(:, 1), hc(:, 2), hc(:, 3), hc(:, 4), vols, labels, OHLC_CLOSE_TO_CLOSE, &
                                365.0_dp, dc, exclude_weekends=.true.)
      call compare('est_hf_c2c_d', nan_m1(vols), 1e-13_dp, 1e-16_dp)
      call compare('est_hf_c2c_d_dates', real(labels, dp), 0.0_dp, 0.5_dp)
      af = [ohlc_annualization_factor('B'), ohlc_annualization_factor('D'), ohlc_annualization_factor('W-FRI'), &
            ohlc_annualization_factor('ME'), ohlc_annualization_factor('2B'), ohlc_annualization_factor('15MIN'), &
            ohlc_annualization_factor('H'), ohlc_annualization_factor('QS'), ohlc_annualization_factor('ys'), &
            ohlc_annualization_factor('C'), ohlc_annualization_factor('XYZ', known), ohlc_annualization_factor('3'), &
            ohlc_annualization_factor('W-'), ohlc_annualization_factor('')]
      call compare('est_annualization', af, 1e-15_dp, 0.0_dp)
      call check_true('est_annualization_unknown', .not. known)

      ! forward targets
      pv = v4(:, 1)
      h5 = forecast_horizon_t('1w', 5)
      call compare('est_target_var', nan_m1(make_forward_variance_target(pv, h5, 252.0_dp)), 1e-13_dp, 1e-18_dp)
      call compare('est_target_vol', nan_m1(make_forward_volatility_target(pv, forecast_horizon_t('3d', 3), &
                                                                           365.0_dp)), 1e-13_dp, 1e-18_dp)

      ! features
      two = [character(len=vol_name_len) :: 'parkinson', 'rogers_satchell']
      allocate (adj(n))
      adj(1) = nan()
      adj(2:) = log(c(2:)) - log(c(:n - 1))
      call build_volatility_features(v4(:, [1, 3]), two, fvol, fnv, adj, windows=[1, 5, 21], lags=[1, 2])
      call compare('est_features_vol', nan_m1(reshape(fvol, [size(fvol)])), 1e-12_dp, 1e-16_dp)
      call build_volatility_features(v4(:, [1, 3]), two, fvar, fnr, windows=[5, 1, 10], lags=[integer ::], &
                                     annualization_factor=260.0_dp, feature_space=SPACE_VARIANCE)
      call compare('est_features_var', nan_m1(reshape(fvar, [size(fvar)])), 1e-12_dp, 1e-18_dp)
      call check_true('est_feature_names', size(fnv) == 15 .and. fnv(5) == 'parkinson_lwma5_vol' .and. &
                      fnv(9) == 'rogers_satchell_lag1_vol' .and. fnv(15) == 'downside_return_current_vol' .and. &
                      size(fnr) == 10 .and. fnr(4) == 'parkinson_mean10_var' .and. fnr(10) == 'rogers_satchell_lwma10_var')

      ! fits on the first 250 rows and predictions on rows 261..300
      tvol = make_forward_volatility_target(pv, h5, 252.0_dp)
      tvar = make_forward_variance_target(pv, h5, 252.0_dp)
      cfg(1) = vol_forecast_config()
      cfg(2) = vol_forecast_config(feature_columns(fnv, ['parkinson_mean5_vol']))
      cfg(3) = vol_forecast_config(feature_columns(fnv, ['parkinson_current_vol']), ewma_decay=0.9_dp)
      cfg(4) = vol_forecast_config(feature_columns(fnr, [character(len=vol_name_len) :: 'parkinson_current_var', &
                                   'parkinson_mean5_var', 'parkinson_mean10_var']), SPACE_VARIANCE)
      cfg(5) = vol_forecast_config(feature_columns(fnv, [character(len=vol_name_len) :: 'parkinson_current_vol', &
                                   'parkinson_lwma5_vol', 'rogers_satchell_mean21_vol', 'downside_return_current_vol', &
                                   'parkinson_lag2_vol']))
      do i = 1, 5
         if (i == 4) then
            feats = fvar
            tgt = tvar
         else
            feats = fvol
            tgt = tvol
         end if
         fit = fit_volatility_forecaster(feats(:250, :), tgt(:250), models(i), cfg(i))
         call compare('est_fit_'//trim(fit_keys(i)), nan_m1([fit%intercept, fit%coefficients, &
                      fit%residual_sum_squares, real([fit%n_obs, fit%training_start, fit%training_end], dp), &
                      merge(fit%ewma_state, nan(), fit%has_ewma_state)]), 1e-10_dp, 1e-14_dp)
         pred = predict_volatility_forecaster(fit, feats(261:300, :), 261)
         call forecast_var_vol(pred, cfg(i)%space, pvar, pvol)
         call compare('est_pred_'//trim(fit_keys(i)), [pvar, pvol], 1e-10_dp, 1e-14_dp)
      end do

      ! walk-forward forecasts, their losses and comparisons with the expanding mean
      do k = 1, 6
         i = wf_case(k)
         if (i == 4) then
            feats = fvar
         else
            feats = fvol
         end if
         res(k) = walk_forward_volatility_forecast(feats, pv, h5, models(i), cfg(i), 252.0_dp, 60, 20, wf_window(k))
         call compare(trim(wf_keys(k))//'_pred', nan_m1([res(k)%predicted_variances, res(k)%predicted_volatilities]), &
                      1e-10_dp, 1e-14_dp)
         call compare(trim(wf_keys(k))//'_real', nan_m1([res(k)%realized_variances, res(k)%realized_volatilities]), &
                      1e-13_dp, 1e-18_dp)
         call compare(trim(wf_keys(k))//'_meta', real([res(k)%refit_ids, res(k)%training_starts, res(k)%training_ends, &
                      res(k)%training_n_obs, res(k)%target_starts, res(k)%target_ends], dp), 0.0_dp, 0.5_dp)
         call compare(trim(wf_keys(k))//'_refits', real(res(k)%refit_origins, dp), 0.0_dp, 0.5_dp)
         x = [real(dp) ::]
         do j = 1, size(res(k)%fits)
            associate (f => res(k)%fits(j))
               x = [x, f%intercept, f%coefficients, f%residual_sum_squares, real(f%n_obs, dp), &
                    merge(f%ewma_state, -1.0_dp, f%has_ewma_state)]
            end associate
         end do
         call compare(trim(wf_keys(k))//'_fits', x, 1e-10_dp, 1e-14_dp)

         ev = evaluate_volatility_forecast(res(k))
         call compare(trim(wf_keys(k))//'_eval', [real(ev%n_obs, dp), ev%volatility_rmse, ev%volatility_mae, &
                      ev%volatility_bias, ev%variance_mse, ev%variance_qlike], 1e-10_dp, 1e-15_dp)
      end do
      do k = 2, 6
         if (k == 5) cycle
         cp = compare_volatility_forecasts(res(k), res(1), 1e-6_dp)
         call compare(trim(wf_keys(k))//'_cmp', [real(cp%n_obs, dp), cp%volatility_rmse_gain, cp%volatility_mae_gain, &
                      cp%absolute_volatility_bias_gain, cp%variance_mse_gain, cp%variance_qlike_gain], 1e-9_dp, 1e-14_dp)
      end do
   end subroutine estimation_cases

   function sort_abs(x) result(y)
      real(dp), intent(in) :: x(:)
      real(dp) :: y(size(x)), t
      integer :: i, j
      y = abs(x)
      do i = 2, size(y)
         t = y(i)
         j = i - 1
         do while (j >= 1)
            if (y(j) <= t) exit
            y(j + 1) = y(j)
            j = j - 1
         end do
         y(j + 1) = t
      end do
   end function sort_abs

   function c_order_l(m) result(f)
      logical, intent(in) :: m(:, :)
      logical :: f(size(m))
      f = reshape(transpose(m), [size(m)])
   end function c_order_l

   !> Brownian-bridge weights on deterministic inputs (the Python levels use its own
   !> generator, so this checks structure: forced hits and the bound ordering)
   subroutine bridge_case()
      real(dp) :: lv(3, 5, 2), cv(3, 5, 2)
      real(dp), allocatable :: w(:, :)
      logical :: eligible(4, 2)
      integer :: t
      do t = 1, 5
         lv(:, t, 1) = [100.0_dp, 99.0_dp, 98.0_dp] - 0.2_dp*t
         lv(:, t, 2) = [101.0_dp, 96.0_dp, 120.0_dp] + 0.1_dp*t
         cv(:, t, :) = 0.0004_dp*(t - 1)
      end do
      eligible = .true.
      eligible(2, 1) = .false.
      w = barrier_hit_weights(lv, cv, [1, 2], [97.0_dp, 96.5_dp], eligible)
      if (all(w(:, 1) <= w(:, 2) + 1e-15_dp) .and. all(w(:, 2) <= w(:, 3) + 1e-15_dp) .and. w(2, 1) == 1.0_dp) then
         n_pass = n_pass + 1
         write (*, '(a)') 'PASS prod_bridge_structure'
      else
         n_fail = n_fail + 1
         write (*, '(a)') 'FAIL prod_bridge_structure'
      end if
   end subroutine bridge_case

   subroutine lsv_pde_case(key, pricer, m, chain)
      character(len=*), intent(in) :: key
      type(logsv_pde_pricer_t), intent(in) :: pricer
      type(lsv_model_t), intent(in) :: m
      type(option_chain_t), intent(in) :: chain
      type(logsv_pde_result_t) :: r
      real(dp), allocatable :: dg(:)
      integer :: e
      r = pricer%price_chain_detailed(chain, m)
      call compare(key//'_prices', flatten(r%prices), 1e-9_dp, 1e-10_dp)
      allocate (dg(0))
      do e = 1, 2
         dg = [dg, r%expiries(e)%mass, r%expiries(e)%normalized_forward, r%expiries(e)%negative_mass, &
               r%expiries(e)%max_parity_error, r%boundary_mass(e)%absolute_total]
      end do
      dg = [dg, r%peak_negative_mass(), real(size(r%steps), dp)]
      call compare(key//'_diag', dg, 1e-6_dp, 1e-14_dp)
      call compare(key//'_clamped', [sum(r%steps%jump_clamped_mass, mask=r%steps%jump_clamped_mass == &
                                         r%steps%jump_clamped_mass)], 1e-6_dp, 1e-18_dp)
   end subroutine lsv_pde_case

   logical function has_key(key)
      character(len=*), intent(in) :: key
      real(dp), allocatable :: v(:)
      call get_ref(key, v, has_key)
   end function has_key

end program test_python_reference
