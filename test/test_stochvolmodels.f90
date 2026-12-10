!> Regression and consistency tests for fstochvolmodels. Reference values come from
!> the Python StochVolModels examples and tests and from numpy.random.RandomState.
program test_stochvolmodels
   use stochvolmodels
   implicit none
   integer :: n_fail = 0, n_pass = 0

   call test_rng_matches_numpy()
   call test_paths_match_python()
   call test_bsm()
   call test_quickstart_reference()
   call test_put_call_parity_fourier()
   call test_heston_reference()
   call test_controlled_fourier()
   call test_logsv_fourier_vs_mc()
   call test_heston_fourier_vs_mc()
   call test_vol_moments_vs_mc()
   call test_moments_match_python()
   call test_mgf_normalization()
   call test_inverse_measure()
   call test_gmm_and_varswap()
   call test_backbone()
   call test_calibration_modes()
   call test_lsv_mc_vs_pde()
   call test_hawkes_calibration()
   call test_regime_switch_mc_vs_fourier()
   call test_factor_hjm_documented_smiles()

   write (*, '(/,a,i0,a,i0,a)') 'tests passed: ', n_pass, ', failed: ', n_fail
   if (n_fail > 0) error stop 1

contains

   subroutine check(name, ok, detail)
      character(len=*), intent(in) :: name
      logical, intent(in) :: ok
      character(len=*), intent(in), optional :: detail
      if (ok) then
         n_pass = n_pass + 1
         write (*, '(a,a)') 'PASS ', name
      else
         n_fail = n_fail + 1
         if (present(detail)) then
            write (*, '(a,a,a,a)') 'FAIL ', name, ': ', detail
         else
            write (*, '(a,a)') 'FAIL ', name
         end if
      end if
   end subroutine check

   function fmt(x) result(s)
      real(dp), intent(in) :: x(:)
      character(len=:), allocatable :: s
      character(len=400) :: buf
      write (buf, '(*(es14.6))') x
      s = trim(buf)
   end function fmt

   subroutine test_rng_matches_numpy()
      type(rng_t) :: rng
      real(dp) :: w(3, 2), u(3), z(3)
      integer :: i
      call rng%seed(10)
      call rng_normal(w, rng)  ! numpy normal(size=(2, 3)) row-major
      call check('RandomState(10).normal matches numpy', all(abs(reshape(w, [6]) - [1.331586504129518_dp, &
                 0.7152789743984055_dp, -1.5454002921112682_dp, -0.00838384992852226_dp, 0.6213359738904805_dp, &
                 -0.7200855607188968_dp]) < 1e-15_dp), fmt(reshape(w, [6])))
      call rng%seed(0)
      do i = 1, 3
         u(i) = rng%uniform()
      end do
      call check('RandomState(0).random_sample matches numpy', &
                 all(abs(u - [0.5488135039273248_dp, 0.7151893663724195_dp, 0.6027633760716439_dp]) < 1e-16_dp))
      call rng%seed(huge(1))
      call rng%seed(-1)  ! -1 -> 2**32-1 after masking
      call rng_normal(z, rng)
      call check('RandomState(2**32-1).standard_normal matches numpy', &
                 all(abs(z - [0.6484086742306527_dp, 0.6693235306338161_dp, -1.0805437227474493_dp]) < 1e-15_dp), fmt(z))
   end subroutine test_rng_matches_numpy

   !> reference values from the unmodified Python kernels simulate_logsv_x_vol_terminal and
   !> get_randoms_for_chain_valuation run on numpy (numba stubbed out), seed 17
   subroutine test_paths_match_python()
      type(logsv_paths_t) :: paths
      real(dp) :: got(8)
      real(dp), parameter :: ref(8) = [0.9930775615095367_dp, 0.9248132494459398_dp, 0.44567224593907445_dp, &
                                       -1.2727039193581526_dp, 1.9599374219084287_dp, 1.093234769099438_dp, &
                                       -0.01024853210513406_dp, 0.7824944683885384_dp]
      paths = logsv_simulate_paths(LOGSV_BTC_PARAMS(), [0.0_dp, 0.04289242541152263_dp, 0.10122575874485597_dp, &
                                   0.1984479809670782_dp, 0.4317813143004115_dp], 1.0_dp, 4096, 360, 17)
      got = [mean(paths%assets(:, 5)), mean(paths%sigma(:, 5)), mean(paths%quadratic_variance(:, 5)), &
             paths%log_returns(1, 5), paths%sigma(1, 5), paths%quadratic_variance(1, 5), &
             paths%log_returns(4096, 5), paths%sigma(4096, 5)]
      call check('LogSV seeded paths reproduce the Python kernel', all(abs(got - ref) <= 1e-10_dp*max(1.0_dp, abs(ref))), &
                 fmt(got - ref))
   end subroutine test_paths_match_python

   subroutine test_bsm()
      real(dp) :: c, p, v, vi, vn
      c = bsm_price(100.0_dp, 110.0_dp, 0.5_dp, 0.3_dp, 'C')
      p = bsm_price(100.0_dp, 110.0_dp, 0.5_dp, 0.3_dp, 'P')
      call check('Black put-call parity', abs(c - p - (100.0_dp - 110.0_dp)) < 1e-12_dp)
      vi = bsm_implied_vol(100.0_dp, 110.0_dp, 0.5_dp, c, 'C')
      call check('Black implied vol round trip', abs(vi - 0.3_dp) < 1e-12_dp)
      v = bsm_price(1.0_dp, 0.5_dp, 0.1_dp, 1.7_dp, 'P', 0.95_dp)
      call check('Black implied vol round trip, deep OTM put, discounted', &
                 abs(bsm_implied_vol(1.0_dp, 0.5_dp, 0.1_dp, v, 'P', 0.95_dp) - 1.7_dp) < 1e-10_dp)
      call check('implied vol below intrinsic is NaN', is_nan(bsm_implied_vol(1.0_dp, 0.5_dp, 0.1_dp, 0.4_dp, 'C')))
      vn = bachelier_price(1.0_dp, 1.1_dp, 2.0_dp, 0.25_dp, 'C')
      call check('Bachelier implied vol round trip', &
                 abs(bachelier_implied_vol(1.0_dp, 1.1_dp, 2.0_dp, vn, 'C') - 0.25_dp) < 1e-10_dp)
   end subroutine test_bsm

   !> examples/getting_started/quickstart.py asserts these values with rtol 5e-6
   subroutine test_quickstart_reference()
      type(logsv_params_t) :: params
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: prices(:), ivols(:)
      real(dp) :: price, ivol
      params = logsv_params(sigma0=1.0_dp, theta=1.0_dp, kappa1=5.0_dp, kappa2=5.0_dp, beta=0.2_dp, volvol=2.0_dp)
      call logsv_price_vanilla(params, 0.25_dp, 1.0_dp, 1.0_dp, 'C', price, ivol)
      chain = get_uniform_chain([0.25_dp, 0.5_dp], [1.0_dp, 1.0_dp], [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])
      prices = logsv_price_chain(chain, params)
      ivols = chain%compute_model_ivols_from_chain_data(prices)
      call check('quickstart vanilla price 0.197698', abs(price/0.197698_dp - 1.0_dp) < 5e-6_dp, fmt([price]))
      call check('quickstart vanilla ivol 1.001478', abs(ivol/1.001478_dp - 1.0_dp) < 5e-6_dp, fmt([ivol]))
      call check('quickstart 6m ATM price 0.275623', abs(prices(2)%v(3)/0.275623_dp - 1.0_dp) < 5e-6_dp, &
                 fmt([prices(2)%v(3)]))
      call check('quickstart 6m ATM ivol 0.997347', abs(ivols(2)%v(3)/0.997347_dp - 1.0_dp) < 5e-6_dp, &
                 fmt([ivols(2)%v(3)]))
   end subroutine test_quickstart_reference

   subroutine test_put_call_parity_fourier()
      type(logsv_params_t) :: params
      real(dp), allocatable :: pc(:), vc(:), pp(:), vp(:)
      real(dp) :: k(3)
      k = [80.0_dp, 100.0_dp, 120.0_dp]
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      call logsv_price_slice(params, 1.0_dp, 100.0_dp, k, ['C', 'C', 'C'], pc, vc, discfactor=0.97_dp)
      call logsv_price_slice(params, 1.0_dp, 100.0_dp, k, ['P', 'P', 'P'], pp, vp, discfactor=0.97_dp)
      call check('LogSV Fourier put-call parity', all(abs(pc - pp - 0.97_dp*(100.0_dp - k)) < 1e-10_dp))
      call check('LogSV call and put IVs agree', all(abs(vc - vp) < 1e-8_dp), fmt(vc - vp))
   end subroutine test_put_call_parity_fourier

   !> tests/test_fourier_reference_cases.py: legacy 1000-node grid and a published benchmark
   subroutine test_heston_reference()
      type(heston_params_t) :: p
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: legacy(:), wide(:)
      real(dp), parameter :: k(4) = [60.0_dp, 70.0_dp, 100.0_dp, 140.0_dp]
      real(dp), parameter :: legacy_ref(4) = [44.32625418_dp, 35.85852936_dp, 13.06885163_dp, 0.22052944_dp]
      real(dp), parameter :: published(4) = [44.32997507_dp, 35.84976970_dp, 13.08467014_dp, 0.29577444_dp]
      p = heston_params(v0=0.04_dp, theta=0.04_dp, kappa=0.5_dp, rho=-0.9_dp, volvol=1.0_dp)
      chain = slice_to_chain(10.0_dp, 100.0_dp, k, ['C', 'C', 'C', 'C'])
      legacy = heston_price_chain(chain, p)
      call check('Heston legacy 1000-node prices', all(abs(legacy(1)%v - legacy_ref) < 1e-7_dp), fmt(legacy(1)%v))
      wide = heston_chain_pricer(p, chain, vol_scaler=5.6_dp/160.0_dp, max_phi=3201)
      call check('Heston wide grid matches published PyFENG benchmark', all(abs(wide(1)%v - published) < 1e-6_dp), &
                 fmt(wide(1)%v - published))
   end subroutine test_heston_reference

   !> controlled quadrature at default settings (1e-6 premium tolerance) reaches the
   !> published wing price that the legacy 1000-node grid misses by 0.075
   subroutine test_controlled_fourier()
      type(heston_params_t) :: p
      type(logsv_params_t) :: lp
      type(option_chain_t) :: chain
      type(fourier_settings_t) :: fs
      type(vec_t), allocatable :: pr(:), wide(:)
      real(dp), parameter :: k(4) = [60.0_dp, 70.0_dp, 100.0_dp, 140.0_dp]
      real(dp), parameter :: published(4) = [44.32997507_dp, 35.84976970_dp, 13.08467014_dp, 0.29577444_dp]
      p = heston_params(v0=0.04_dp, theta=0.04_dp, kappa=0.5_dp, rho=-0.9_dp, volvol=1.0_dp)
      chain = slice_to_chain(10.0_dp, 100.0_dp, k, ['C', 'C', 'C', 'C'])
      pr = heston_price_chain(chain, p, fs)
      call check('controlled Heston matches published benchmark to 1e-6', all(abs(pr(1)%v - published) < 1e-6_dp), &
                 fmt(pr(1)%v - published))
      lp = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      chain = get_uniform_chain([1.0_dp/52.0_dp, 0.5_dp, 2.0_dp], [100.0_dp], [70.0_dp, 90.0_dp, 100.0_dp, 115.0_dp, 150.0_dp])
      pr = logsv_chain_pricer(lp, chain, fourier=fs)
      wide = logsv_chain_pricer(lp, chain, vol_scaler=5.6_dp/400.0_dp, max_phi=8001)
      call check('controlled LogSV agrees with a wide dense grid within tolerance', &
                 maxval(abs(flatten(pr) - flatten(wide))) < 2e-6_dp, fmt([maxval(abs(flatten(pr) - flatten(wide)))]))
   end subroutine test_controlled_fourier

   subroutine test_logsv_fourier_vs_mc()
      type(logsv_params_t) :: params
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: fp(:), mp(:), se(:)
      real(dp) :: maxz
      integer :: i
      call set_seed(3)
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      chain = get_uniform_chain([0.25_dp, 1.0_dp], [1.0_dp], [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])
      fp = logsv_price_chain(chain, params)
      call logsv_model_mc_price_chain(chain, params, mp, se, nb_path=100000)
      maxz = 0.0_dp
      do i = 1, 2
         maxz = max(maxz, maxval(abs(fp(i)%v - mp(i)%v)/(se(i)%v + 2e-4_dp)))
      end do
      call check('LogSV Fourier prices within MC error', maxz < 4.0_dp, fmt([maxz]))
   end subroutine test_logsv_fourier_vs_mc

   subroutine test_heston_fourier_vs_mc()
      type(heston_params_t) :: p
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: fp(:), mp(:), se(:)
      real(dp) :: maxz
      integer :: i
      call set_seed(5)
      p = heston_params(v0=0.04_dp, theta=0.04_dp, kappa=2.0_dp, rho=-0.7_dp, volvol=0.3_dp)
      chain = get_uniform_chain([0.25_dp, 1.0_dp], [1.0_dp], [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])
      fp = heston_price_chain(chain, p)
      call heston_mc_chain_pricer(chain, p, mp, se, nb_path=100000)
      maxz = 0.0_dp
      do i = 1, 2
         maxz = max(maxz, maxval(abs(fp(i)%v - mp(i)%v)/(se(i)%v + 2e-4_dp)))
      end do
      call check('Heston Fourier prices within Euler MC error', maxz < 4.0_dp, fmt([maxz]))
      call heston_qe_m_chain_pricer(chain, p, mp, se, nb_path=100000, seed=11)
      maxz = 0.0_dp
      do i = 1, 2
         maxz = max(maxz, maxval(abs(fp(i)%v - mp(i)%v)/(se(i)%v + 1e-4_dp)))
      end do
      call check('Heston Fourier prices within QE-M MC error', maxz < 4.0_dp, fmt([maxz]))
   end subroutine test_heston_fourier_vs_mc

   subroutine test_vol_moments_vs_mc()
      type(logsv_params_t) :: params
      real(dp), allocatable :: x(:), sigma(:), qvar(:), m(:)
      real(dp) :: ev, mc_ev, qv, mc_qv
      call set_seed(7)
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      call logsv_simulate_terminal_values(params, 1.0_dp, 100000, x, sigma, qvar)
      m = compute_analytic_vol_moments(params, 1.0_dp, n_terms=4)
      ev = m(1) + params%theta
      mc_ev = mean(sigma)
      call check('E[sigma_T] analytic vs MC', abs(ev - mc_ev) < 3e-3_dp, fmt([ev, mc_ev]))
      qv = compute_analytic_qvar(params, 1.0_dp)
      mc_qv = mean(qvar)
      call check('E[I_T]/T analytic vs MC', abs(qv - mc_qv) < 3e-3_dp, fmt([qv, mc_qv]))
   end subroutine test_vol_moments_vs_mc

   !> densities integrate to one and the martingale MGF value at phi = -1 is one
   !> reference values from the Python moments module (eigendecomposition branch)
   subroutine test_moments_match_python()
      type(logsv_params_t) :: params
      real(dp) :: got(11)
      real(dp), parameter :: ref(11) = [-7.5905015439902464e-03_dp, 1.1106048659074271e-02_dp, &
         7.2502268324102016e-04_dp, 7.4261178252554350e-04_dp, 1.3267826070469009e-02_dp, 4.9428128640609630e-03_dp, &
         7.0024147584051444e-04_dp, 2.5619475889761484e-04_dp, 6.3888823745834926e-05_dp, 5.0018623512313335e-05_dp, &
         1.2705465171531652e-01_dp]
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      got = [compute_analytic_vol_moments(params, 1.0_dp, 4), compute_analytic_vol_moments(params, 0.5_dp, 6, .true.), &
             compute_analytic_qvar(params, 2.0_dp)]
      call check('LogSV moments reproduce the Python module', all(abs(got - ref) <= 1e-12_dp*max(1e-3_dp, abs(ref))), &
                 fmt(got - ref))
   end subroutine test_moments_match_python

   subroutine test_mgf_normalization()
      type(logsv_params_t) :: params
      real(dp), allocatable :: grid(:), pdf(:)
      complex(dp), allocatable :: a(:, :), lm(:)
      complex(dp) :: phi(2), z(2)
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      grid = linspace(-2.0_dp, 1.5_dp, 701)
      pdf = logsv_pdfs(params, 1.0_dp, grid)
      call check('LogSV log-return density integrates to one', abs(sum(pdf) - 1.0_dp) < 1e-3_dp, fmt([sum(pdf)]))
      grid = linspace(0.0_dp, 2.0_dp, 801)
      pdf = logsv_pdfs(params, 1.0_dp, grid, variable_type=VAR_SIGMA)
      call check('LogSV volatility density integrates to one', abs(sum(pdf) - 1.0_dp) < 5e-3_dp, fmt([sum(pdf)]))
      ! E[exp(-phi X)] at phi = 0 and phi = -1 (the forward martingale) equal one
      phi = [(0.0_dp, 0.0_dp), (-1.0_dp, 0.0_dp)]
      z = (0.0_dp, 0.0_dp)
      call compute_logsv_a_mgf_grid(1.0_dp, phi, z, z, params%sigma0, params%theta, params%kappa1, params%kappa2, &
                                    params%beta, params%volvol, a, lm)
      call check('LogSV MGF normalization and martingale', all(abs(lm) < 1e-6_dp), fmt([real(lm), aimag(lm)]))
   end subroutine test_mgf_normalization

   !> inverse-measure Fourier prices agree with spot-measure prices of inverse payoffs
   subroutine test_inverse_measure()
      type(logsv_params_t) :: params
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: ps(:), pi_(:)
      real(dp), allocatable :: mma(:)
      params = logsv_params(sigma0=0.8_dp, theta=0.8_dp, kappa1=2.0_dp, kappa2=2.0_dp, beta=0.3_dp, volvol=1.0_dp)
      chain = slice_to_chain(0.5_dp, 1.0_dp, [0.8_dp, 1.0_dp, 1.2_dp], ['P', 'C', 'C'])
      ps = logsv_chain_pricer(params, chain, is_spot_measure=.true.)
      pi_ = logsv_chain_pricer(params, chain, is_spot_measure=.false.)
      ! for F = 1 the coin-measure premium of a vanilla equals the spot-measure premium
      mma = ps(1)%v
      call check('spot and inverse measure prices agree', all(abs(mma - pi_(1)%v) < 2e-3_dp), fmt(mma - pi_(1)%v))
   end subroutine test_inverse_measure

   subroutine test_gmm_and_varswap()
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: p(:)
      real(dp), allocatable :: k(:), vs(:)
      chain = get_uniform_chain([0.5_dp], [1.0_dp], [0.9_dp, 1.0_dp, 1.1_dp])
      p = gmm_vanilla_chain_pricer([1.0_dp], [-0.5_dp*0.3_dp**2], [0.3_dp], chain)
      call check('one-component GMM equals Black', all(abs(p(1)%v - bsm_slice_prices(0.5_dp, 1.0_dp, &
                 chain%strikes_ttms(1)%v, [0.3_dp, 0.3_dp, 0.3_dp], chain%optiontypes_ttms(1)%v)) < 1e-14_dp))
      k = linspace(0.2_dp, 3.0_dp, 281)
      chain = get_uniform_chain([0.5_dp], [1.0_dp], k, flat_vol=0.4_dp)
      vs = chain%get_slice_varswap_strikes(floor_with_atm_vols=.false.)
      call check('variance swap strike of a flat 40% smile', abs(vs(1) - 0.4_dp) < 2e-3_dp, fmt(vs))
   end subroutine test_gmm_and_varswap

   subroutine test_backbone()
      type(logsv_params_t) :: params, pb
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: p1(:), p2(:), mp(:), se(:)
      real(dp), allocatable :: etas(:), model_vs(:)
      real(dp) :: maxz
      integer :: i
      params = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
      chain = get_uniform_chain([0.25_dp, 0.5_dp, 1.0_dp], [1.0_dp], [0.9_dp, 1.0_dp, 1.1_dp])
      ! unit backbone reproduces the plain model
      pb = params
      call pb%set_vol_backbone([0.25_dp, 0.5_dp, 1.0_dp], [1.0_dp, 1.0_dp, 1.0_dp])
      p1 = logsv_price_chain(chain, params)
      p2 = logsv_price_chain(chain, pb)
      maxz = 0.0_dp
      do i = 1, 3
         maxz = max(maxz, maxval(abs(p1(i)%v - p2(i)%v)))
      end do
      call check('unit vol backbone reproduces the plain model', maxz < 1e-12_dp, fmt([maxz]))
      ! backbone bootstrapped to var-swap quotes 0.45, 0.42, 0.40
      etas = fit_model_vol_backbone_to_varswaps(params, [0.25_dp, 0.5_dp, 1.0_dp], [0.45_dp, 0.42_dp, 0.40_dp])
      call pb%set_vol_backbone([0.25_dp, 0.5_dp, 1.0_dp], etas)
      model_vs = compute_sqrt_qvar_t(params, [0.25_dp])
      call check('backbone first loading matches var swap', abs(etas(1)*model_vs(1) - 0.45_dp) < 1e-12_dp)
      p2 = logsv_price_chain(chain, pb)
      call set_seed(9)
      call logsv_model_mc_price_chain(chain, pb, mp, se, nb_path=100000)
      maxz = 0.0_dp
      do i = 1, 3
         maxz = max(maxz, maxval(abs(p2(i)%v - mp(i)%v)/(se(i)%v + 2e-4_dp)))
      end do
      call check('backbone Fourier prices within MC error', maxz < 4.0_dp, fmt([maxz]))
   end subroutine test_backbone

   !> variance-swap backbone calibration and the fixed-random Monte Carlo engine
   subroutine test_calibration_modes()
      type(option_chain_t) :: chain
      type(logsv_params_t) :: start, fit
      type(vec_t), allocatable :: v0(:), v1(:)
      real(dp), allocatable :: mids(:), vs(:)
      real(dp) :: e0, e1
      integer :: istat
      chain = get_btc_test_chain_data()
      mids = flatten(chain%get_mid_vols())
      start = LOGSV_BTC_PARAMS()
      start%beta = 0.5_dp; start%volvol = 1.0_dp
      fit = logsv_calibrate_model_params_to_chain(chain, start, model_calibration_type=LOGSV_PARAMS_WITH_VARSWAP_FIT, &
                                                  constraints_type=CONSTRAINT_MMA_MARTINGALE, istat=istat)
      vs = chain%get_slice_varswap_strikes()
      call check('var-swap backbone calibration fits the var-swap term structure', fit%has_backbone() .and. &
                 all(abs(compute_sqrt_qvar_t(fit, chain%ttms(1:1))*fit%backbone_etas(1) - vs(1)) < 1e-10_dp))
      v0 = logsv_compute_model_ivols_for_chain(chain, start)
      v1 = logsv_compute_model_ivols_for_chain(chain, fit)
      e0 = sum((flatten(v0) - mids)**2); e1 = sum((flatten(v1) - mids)**2)
      call check('var-swap backbone calibration reduces the IV error', istat == 0 .and. e1 < e0, fmt([e0, e1]))
      start = logsv_params(sigma0=1.0_dp, theta=0.8_dp, kappa1=2.21_dp, kappa2=2.18_dp, beta=0.0_dp, volvol=1.2_dp)
      fit = logsv_calibrate_model_params_to_chain(chain, start, model_calibration_type=LOGSV_PARAMS4, &
                                                  calibration_engine=ENGINE_MC, nb_path=2000, seed=3, istat=istat)
      v0 = logsv_compute_model_ivols_for_chain(chain, start)
      v1 = logsv_compute_model_ivols_for_chain(chain, fit)
      e0 = sum((flatten(v0) - mids)**2); e1 = sum((flatten(v1) - mids)**2)
      call check('Monte Carlo engine calibration reduces the IV error', e1 < e0, fmt([e0, e1]))
   end subroutine test_calibration_modes

   !> LSV Monte Carlo (leverage surface, backbone, fixed jump) against the LSV forward PDE
   subroutine test_lsv_mc_vs_pde()
      type(logsv_params_t) :: params
      type(leverage_surface_t) :: lev
      type(lsv_model_t) :: model
      type(option_chain_t) :: chain
      type(logsv_pde_pricer_t) :: lp
      type(vec_t), allocatable :: pde(:)
      type(lsv_mc_result_t) :: mc
      real(dp) :: worst, z
      integer :: i
      params = logsv_params(0.4_dp, 0.35_dp, 2.0_dp, 3.0_dp, -0.4_dp, 0.9_dp)
      call params%set_vol_backbone([0.1_dp, 0.5_dp, 2.0_dp], [1.15_dp, 0.9_dp, 1.05_dp])
      lev = new_leverage_surface([0.1_dp, 0.5_dp, 1.0_dp], grid1d_uniform(-1.5_dp, 1.5_dp, 7), &
                                 transpose(reshape([1.25_dp, 1.15_dp, 1.05_dp, 1.0_dp, 0.96_dp, 0.93_dp, 0.9_dp, &
                                                    1.2_dp, 1.1_dp, 1.03_dp, 1.0_dp, 0.97_dp, 0.95_dp, 0.93_dp, &
                                                    1.15_dp, 1.08_dp, 1.02_dp, 1.0_dp, 0.98_dp, 0.96_dp, 0.95_dp], [7, 3])))
      model = new_lsv_model(params, lev, fixed_log_forward_jump_t(intensity=0.5_dp, jump_size=-0.1_dp))
      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 102.0_dp], [vec_t([85.0_dp, 100.0_dp, 115.0_dp]), &
                               vec_t([70.0_dp, 100.0_dp, 140.0_dp])], [cvec_t(['P ', 'C ', 'C ']), &
                               cvec_t(['P ', 'P ', 'C '])], discfactors=[0.99_dp, 0.96_dp])
      lp = logsv_pde_pricer_t(steps_per_interval=[64])
      pde = lp%price_chain(chain, model)
      mc = lsv_mc_price_chain(chain, model, lsv_mc_config_t(paths=40000, steps_per_year=180, seed=3), invert=.false.)
      worst = 0.0_dp
      do i = 1, 2
         worst = max(worst, maxval(abs(mc%prices(i)%v - pde(i)%v)/(mc%standard_errors(i)%v + 0.002_dp)))
      end do
      write (*, '(a,f6.2)') '   LSV MC vs PDE: worst |diff|/(se + 0.002) = ', worst
      call check('LSV Monte Carlo prices within MC error of the LSV PDE', worst < 4.0_dp)
      z = 0.0_dp
      do i = 1, 2
         z = max(z, abs(mc%expiries(i)%forward_mean - chain%forwards(i))/mc%expiries(i)%forward_standard_error)
      end do
      call check('LSV Monte Carlo forward is a martingale with the jump compensator', z < 4.0_dp)
      call check('LSV Monte Carlo shock correlation', &
                 abs(mc%paths%diffusion_shock_correlation - mc%paths%expected_shock_correlation) < 0.01_dp)
   end subroutine test_lsv_mc_vs_pde

   !> Hawkes calibration recovers a smile generated by known parameters from a perturbed start
   subroutine test_hawkes_calibration()
      type(hawkes_jd_params_t) :: truth, start, fit
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: vols(:), fitted(:)
      real(dp) :: err0, err1
      integer :: ist
      chain = get_uniform_chain([1.0_dp/52.0_dp, 1.0_dp/12.0_dp], [100.0_dp], &
                                [85.0_dp, 92.0_dp, 96.0_dp, 100.0_dp, 104.0_dp, 108.0_dp, 115.0_dp])
      truth%sigma = 0.5_dp
      truth%kappa_m = truth%kappa_p
      truth%beta1_p = 60.0_dp; truth%beta2_p = -60.0_dp
      truth%beta1_m = 80.0_dp; truth%beta2_m = -80.0_dp
      vols = hawkes_compute_model_ivols_for_chain(chain, truth)
      chain%mid_ivs = vols
      chain%bid_ivs = vols
      chain%ask_ivs = vols
      start = truth
      start%sigma = 0.6_dp
      start%mean_p = 0.04_dp
      start%theta_m = 10.0_dp
      err0 = maxval(abs(flatten(hawkes_compute_model_ivols_for_chain(chain, start)) - flatten(vols)))
      fit = hawkes_calibrate_model_params_to_chain(chain, start, istat=ist)
      fitted = hawkes_compute_model_ivols_for_chain(chain, fit)
      err1 = maxval(abs(flatten(fitted) - flatten(vols)))
      write (*, '(a,es9.2,a,es9.2)') '   Hawkes calibration max IV error: start ', err0, ', fitted ', err1
      call check('Hawkes calibration reduces the IV error tenfold', err1 < 0.1_dp*err0)
   end subroutine test_hawkes_calibration

   !> regime-switching LogSV: Monte Carlo under the induced Q dynamics against Fourier prices
   subroutine test_regime_switch_mc_vs_fourier()
      type(regime_switch_params_t) :: p
      type(regime_dynamics_t) :: d(2)
      type(equilibrium_solution_t) :: eq
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: g(:), s(:), mc(:), se(:)
      real(dp) :: worst
      integer :: r, i
      d(1) = regime_dynamics_t(theta=0.15_dp, kappa1=2.6949_dp, kappa2=10.0107_dp, beta=-1.5082_dp, volvol=0.8503_dp)
      d(2) = d(1)
      d(2)%theta = 0.225_dp
      p = new_regime_switch_params(0.15_dp, d, [regime_transition_t(0.10_dp, -0.25_dp/0.75_dp), &
                                   regime_transition_t(1.00_dp, 0.15_dp/1.15_dp)], &
                                   crra_risk_premia_t(utility_power=-0.5_dp, agent_horizon=3.0_dp))
      eq = solve_regime_switch_equilibrium(p)
      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 100.0_dp], &
                               [vec_t([85.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 115.0_dp]), &
                                vec_t([75.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 125.0_dp])], &
                               [cvec_t(['P ', 'P ', 'C ', 'C ', 'C ']), cvec_t(['P ', 'P ', 'C ', 'C ', 'C '])])
      call regime_switch_logsv_chain_pricer(p, chain, g, s, eq)
      worst = 0.0_dp
      do r = 1, 2
         call regime_switch_logsv_mc_chain_pricer(p, chain, mc, se, initial_regime=r, nb_path=40000, seed=5, eq=eq)
         do i = 1, 2
            if (r == 1) then
               worst = max(worst, maxval(abs(mc(i)%v - g(i)%v)/(se(i)%v + 0.01_dp)))
            else
               worst = max(worst, maxval(abs(mc(i)%v - s(i)%v)/(se(i)%v + 0.01_dp)))
            end if
         end do
      end do
      write (*, '(a,f6.2)') '   regime-switching MC vs Fourier: worst |diff|/(se + 0.01) = ', worst
      call check('regime-switching Monte Carlo prices within MC error of Fourier', worst < 4.0_dp)
   end subroutine test_regime_switch_mc_vs_fourier

   !> docs/factor_hjm_stochastic_volatility: the first-order expansion smiles of the RDR Table 2
   !> base scenario slope up for positive betas, down for negative betas, and quote the
   !> documented 2y x 2y vols; the annuity-measure kappa2 bound holds for beta scale -4
   subroutine test_factor_hjm_documented_smiles()
      real(dp), parameter :: times(5) = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 5.0_dp]
      real(dp), parameter :: corr(3, 3) = reshape([1.0_dp, 0.99_dp, 0.97_dp, 0.99_dp, 1.0_dp, 0.98_dp, 0.97_dp, 0.98_dp, &
                                                   1.0_dp], [3, 3])
      real(dp), parameter :: tenors(3) = [2.0_dp, 5.0_dp, 10.0_dp]
      type(mf_rate_logsv_params_t) :: p
      type(vec_t) :: ks(3)
      type(vec_t), allocatable :: pr(:), vols(:)
      real(dp), allocatable :: a(:, :), k0(:), k1(:), k2(:), be(:, :), vv(:), sw(:)
      real(dp) :: fw(3), v0(1), z1(1, 3), z2(1, 8), scales(2), kap(3)
      logical :: ok_up, ok_down, ok_quote
      integer :: s, i
      scales = [1.0_dp, -2.0_dp]
      ok_up = .true.; ok_down = .true.; ok_quote = .true.
      z1 = 0.0_dp
      z2 = 0.0_dp
      do s = 1, 2
         p = new_mf_rate_logsv_params(1.0_dp, 1.0_dp, 0.25_dp, 0.5_dp, term_structure_from_vec(times, scales(s)*[0.2_dp, &
                                      0.2_dp, 0.2_dp]), term_structure_from_scalar(times, 0.2_dp), &
                                      reshape([0.01_dp, 0.01_dp, 0.01_dp], [1, 3]), corr, &
                                      nelson_siegel(0.55_dp, tenors), 'USD', 'BY_YIELD')
         do i = 1, 3
            call p%basis%swap_rate(2.0_dp, default_swap_term_structure(2.0_dp, tenors(i)), z1, z2, 'USD', v0)
            fw(i) = v0(1)
            ks(i)%v = fw(i) + linspace(-0.015_dp, 0.015_dp, 7)
         end do
         call logsv_chain_de_pricer_swap(p, generate_ttms_grid([2.0_dp]), 2.0_dp, fw, ks, pr, vols, order=RATE_ORDER_FIRST)
         do i = 1, 3
            if (s == 1) ok_up = ok_up .and. all(vols(i)%v(2:) - vols(i)%v(:6) > 0.0_dp)
            if (s == 2) ok_down = ok_down .and. all(vols(i)%v(2:) - vols(i)%v(:6) < 0.0_dp)
         end do
         if (s == 1) ok_quote = all(abs(1e4_dp*vols(1)%v([1, 4, 7]) - [96.94_dp, 105.58_dp, 116.48_dp]) <= 0.01_dp)
         if (s == 2) ok_quote = ok_quote .and. all(abs(1e4_dp*vols(1)%v([1, 4, 7]) - [126.62_dp, 104.77_dp, 90.40_dp]) <= 0.01_dp)
      end do
      call check('factor HJM smiles slope with the volatility beta', ok_up .and. ok_down)
      call check('factor HJM 2y x 2y smile matches the documented vols', ok_quote)
      p = new_mf_rate_logsv_params(1.0_dp, 1.0_dp, 0.25_dp, 0.5_dp, term_structure_from_vec(times, -4.0_dp*[0.2_dp, 0.2_dp, &
                                   0.2_dp]), term_structure_from_scalar(times, 0.2_dp), reshape([0.01_dp, 0.01_dp, 0.01_dp], [1, 3]), &
                                   corr, nelson_siegel(0.55_dp, tenors), 'USD', 'BY_YIELD')
      do i = 1, 3
         call p%transform_qa_params(2.0_dp, tenors(i), generate_ttms_grid([2.0_dp]), a, k0, k1, k2, be, vv, sw)
         kap(i) = minval(k2)
      end do
      call check('factor HJM annuity-measure kappa2 matches the documented bound', &
                 all(abs(kap - [0.4704_dp, 0.4551_dp, 0.4288_dp]) <= 1e-4_dp))
   end subroutine test_factor_hjm_documented_smiles

end program test_stochvolmodels
