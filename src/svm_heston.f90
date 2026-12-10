!> Heston model: closed-form affine MGF (Sepp 2007), Fourier chain pricing, Monte Carlo
!> by the historical Euler scheme and by Andersen's QE-M scheme, and calibration.
!>
!>    dv = kappa (theta - v) dt + volvol sqrt(v) dW,  d<W, B> = rho dt.
!>
!> Translates stochvolmodels/models/heston/{params,kernels,model}.py and the legacy
!> code path of stochvolmodels/pricers/heston_pricer.py.
!> References: A. Sepp (2007), Variance swaps under no conditions, Risk;
!> L. Andersen (2008), Simple and efficient simulation of the Heston stochastic
!> volatility model, Journal of Computational Finance 11(3).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_heston
   use svm_kinds, only: dp, sqrt2, is_finite, VAR_LOG_RETURN, VAR_Q_VAR
   use svm_utils, only: vec_t, flatten, set_time_grid
   use svm_random, only: rng_t, rng_normal
   use svm_option_chain, only: option_chain_t, slice_to_chain
   use svm_mgf_pricer, only: get_transform_var_grid, vanilla_slice_pricer_with_mgf_grid, slice_qvar_pricer_with_a_grid
   use svm_mc_payoffs, only: compute_mc_vars_payoff, compute_conditional_mc_payoff
   use svm_optimize, only: objective_t, minimize_slsqp
   use svm_ode, only: ode_system_t, solve_rk45
   use svm_fourier_quadrature, only: chain_transform_t, fourier_settings_t, fourier_plan_t, &
                                     quadrature_diagnostics_t, integrate_vanilla_slice
   use svm_fourier_calibration, only: fourier_model_t, fourier_calibration_t
   use svm_prepared_fourier, only: prepared_model_t, prepared_fourier_grid_t
   implicit none
   private

   type, public :: heston_params_t
      real(dp) :: v0 = 0.04_dp
      real(dp) :: theta = 0.04_dp
      real(dp) :: kappa = 4.0_dp
      real(dp) :: rho = -0.5_dp
      real(dp) :: volvol = 0.4_dp
   contains
      procedure :: to_str => heston_to_str
   end type heston_params_t

   !> simulated Heston paths on an observation grid, arrays (n_paths, n_times)
   type, public :: heston_paths_t
      real(dp), allocatable :: observation_times(:)
      real(dp), allocatable :: assets(:, :), log_returns(:, :), variance(:, :), sigma(:, :), quadratic_variance(:, :)
      integer :: failed_path_count = 0
   end type heston_paths_t

   !> Riccati system (A, B) for the fallback transform
   type, extends(ode_system_t) :: heston_riccati_t
      real(dp) :: kappa = 0.0_dp, theta = 0.0_dp, volvol2 = 0.0_dp
      complex(dp) :: constant = (0.0_dp, 0.0_dp), linear = (0.0_dp, 0.0_dp)
   contains
      procedure :: rhs => riccati_rhs
   end type heston_riccati_t

   !> Heston log transforms from time zero: rows are scenario-major (scenario, expiry)
   type, extends(chain_transform_t), public :: heston_transform_t
      type(heston_params_t), allocatable :: scenarios(:)
      real(dp), allocatable :: ttms(:)
   contains
      procedure :: log_mgfs => heston_transform_log_mgfs
   end type heston_transform_t

   !> Heston model for the controlled Fourier calibration, vector (v0, theta, kappa, rho, volvol)
   type, extends(fourier_model_t) :: heston_fourier_model_t
   contains
      procedure :: transform => heston_model_transform
      procedure :: constraints => heston_model_constraints
   end type heston_fourier_model_t

   !> Heston hooks of a prepared grid: coefficients (A, B) with log M = A + B v0
   type, extends(prepared_model_t), public :: heston_prepared_model_t
      type(heston_params_t) :: params
   contains
      procedure :: coefficients => heston_prepared_coefficients
      procedure :: state_basis => heston_prepared_basis
   end type heston_prepared_model_t

   type, extends(objective_t) :: heston_objective_t
      type(option_chain_t) :: chain
      real(dp), allocatable :: market_vols(:), weights(:)
   contains
      procedure :: f => heston_objective_f
      procedure :: c => heston_objective_c
   end type heston_objective_t

   public :: heston_params, BTC_HESTON_PARAMS
   public :: compute_heston_mgf_grid, heston_chain_pricer, heston_price_chain, heston_price_slice
   public :: heston_compute_model_ivols_for_chain
   public :: simulate_heston_with_increments, simulate_heston_x_vol_terminal, heston_mc_chain_pricer
   public :: qe_m_step, heston_simulate_paths, heston_qe_m_chain_pricer
   public :: heston_calibrate_model_params_to_chain, heston_v0_implied
   public :: heston_log_mgf_grid, heston_affine_coefficients, heston_controlled_chain_pricer
   public :: heston_prepare_fourier

contains

   function heston_params(v0, theta, kappa, rho, volvol) result(p)
      real(dp), intent(in), optional :: v0, theta, kappa, rho, volvol
      type(heston_params_t) :: p
      if (present(v0)) p%v0 = v0
      if (present(theta)) p%theta = theta
      if (present(kappa)) p%kappa = kappa
      if (present(rho)) p%rho = rho
      if (present(volvol)) p%volvol = volvol
   end function heston_params

   function BTC_HESTON_PARAMS() result(p)
      type(heston_params_t) :: p
      p = heston_params(v0=0.8_dp, theta=1.0_dp, kappa=2.0_dp, rho=0.0_dp, volvol=2.0_dp)
   end function BTC_HESTON_PARAMS

   function heston_to_str(self) result(s)
      class(heston_params_t), intent(in) :: self
      character(len=:), allocatable :: s
      character(len=200) :: buf
      write (buf, '(5(a,f0.4))') 'v0=', self%v0, ', theta=', self%theta, ', kappa=', self%kappa, &
         ', rho=', self%rho, ', volvol=', self%volvol
      s = trim(buf)
   end function heston_to_str

   !> closed-form Riccati intercept a and variance loading b over ttm, continuing from
   !> (a_t0, b_t0); log MGF = a + b v0. Formula (14) of Sepp (2007).
   subroutine compute_heston_mgf_grid(v0, theta, kappa, volvol, rho, ttm, phi_grid, psi_grid, log_mgf, a_t, b_t)
      real(dp), intent(in) :: v0, theta, kappa, volvol, rho, ttm
      complex(dp), intent(in) :: phi_grid(:), psi_grid(:)
      complex(dp), intent(out) :: log_mgf(:)
      complex(dp), intent(inout) :: a_t(:), b_t(:)   !< in: a_t0, b_t0; out: a_t1, b_t1
      complex(dp), dimension(size(phi_grid)) :: b1, b0, zeta, exp_zeta, psi_p, psi_m, c_p, c_m
      real(dp) :: volvol2
      volvol2 = volvol*volvol
      b1 = kappa + rho*volvol*phi_grid
      b0 = 0.5_dp*phi_grid*(phi_grid + 1.0_dp) - psi_grid
      zeta = sqrt(b1*b1 - 2.0_dp*b0*volvol2)
      exp_zeta = exp(-zeta*ttm)
      psi_p = -b1 + zeta
      psi_m = b1 + zeta
      c_p = (psi_p + volvol2*b_t)/(2.0_dp*zeta)
      c_m = (psi_m - volvol2*b_t)/(2.0_dp*zeta)
      b_t = -(-psi_m*c_p*exp_zeta + psi_p*c_m)/(volvol2*(c_p*exp_zeta + c_m))
      a_t = a_t - (theta*kappa/volvol2)*(psi_p*ttm + 2.0_dp*log(c_p*exp_zeta + c_m))
      log_mgf = a_t + b_t*v0
   end subroutine compute_heston_mgf_grid

   !> Fourier prices of the chain; default vol_scaler min(0.3, sqrt(v0 T_1)), 1000 nodes
   function heston_chain_pricer(params, chain, variable_type, vol_scaler, max_phi) result(prices)
      type(heston_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      integer, intent(in), optional :: variable_type, max_phi
      real(dp), intent(in), optional :: vol_scaler
      type(vec_t), allocatable :: prices(:)
      complex(dp), allocatable :: phi(:), psi(:), theta(:), a(:), b(:), log_mgf(:)
      real(dp) :: vs, ttm0
      integer :: vt, i
      vt = VAR_LOG_RETURN
      if (present(variable_type)) vt = variable_type
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = min(0.3_dp, sqrt(params%v0*chain%ttms(1)))
      end if
      call get_transform_var_grid(vt, .true., max_phi, vs, phi_grid=phi, psi_grid=psi, theta_grid=theta)
      allocate (a(size(phi)), b(size(phi)), log_mgf(size(phi)))
      a = (0.0_dp, 0.0_dp); b = (0.0_dp, 0.0_dp)
      allocate (prices(chain%n_slices()))
      ttm0 = 0.0_dp
      do i = 1, chain%n_slices()
         call compute_heston_mgf_grid(params%v0, params%theta, params%kappa, params%volvol, params%rho, &
                                      chain%ttms(i) - ttm0, phi, psi, log_mgf, a, b)
         select case (vt)
         case (VAR_LOG_RETURN)
            prices(i)%v = vanilla_slice_pricer_with_mgf_grid(log_mgf, phi, chain%forwards(i), chain%strikes_ttms(i)%v, &
                                                             chain%optiontypes_ttms(i)%v, chain%discfactors(i))
         case (VAR_Q_VAR)
            prices(i)%v = slice_qvar_pricer_with_a_grid(log_mgf, psi, chain%ttms(i), chain%strikes_ttms(i)%v, &
                                                        chain%optiontypes_ttms(i)%v, chain%forwards(i), chain%discfactors(i))
         case default
            error stop 'heston_chain_pricer: variable type not implemented'
         end select
         ttm0 = chain%ttms(i)
      end do
   end function heston_chain_pricer

   !> HestonPricer.price_chain: legacy uniform grid, or controlled adaptive quadrature
   !> when fourier settings are given (Python fourier={})
   function heston_price_chain(chain, params, fourier) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in) :: params
      type(fourier_settings_t), intent(in), optional :: fourier
      type(vec_t), allocatable :: prices(:)
      if (present(fourier)) then
         prices = heston_controlled_chain_pricer(params, chain, fourier)
      else
         prices = heston_chain_pricer(params, chain)
      end if
   end function heston_price_chain

   function heston_compute_model_ivols_for_chain(chain, params, prices) result(ivols)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out), optional :: prices(:)
      type(vec_t), allocatable :: ivols(:), p(:)
      p = heston_chain_pricer(params, chain)
      ivols = chain%compute_model_ivols_from_chain_data(p)
      if (present(prices)) call move_alloc(p, prices)
   end function heston_compute_model_ivols_for_chain

   subroutine heston_price_slice(params, ttm, forward, strikes, optiontypes, prices, ivols, discfactor)
      type(heston_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm, forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), allocatable, intent(out) :: prices(:), ivols(:)
      real(dp), intent(in), optional :: discfactor
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: p(:), v(:)
      chain = slice_to_chain(ttm, forward, strikes, optiontypes, discfactor)
      p = heston_chain_pricer(params, chain)
      v = chain%compute_model_ivols_from_chain_data(p)
      prices = p(1)%v
      ivols = v(1)%v
   end subroutine heston_price_slice

   !> advance Heston states with sqrt(dt)-scaled increments w0, w1 (nb_path, nb_steps);
   !> left-point integrated variance and variance floor 1e-4 (historical Euler)
   subroutine simulate_heston_with_increments(x, var, qvar, theta, kappa, rho, volvol, dt, w0, w1)
      real(dp), intent(inout) :: x(:), var(:), qvar(:)
      real(dp), intent(in) :: theta, kappa, rho, volvol, dt, w0(:, :), w1(:, :)
      real(dp) :: rho_1, s, s2dt
      integer :: t, p
      rho_1 = sqrt(1.0_dp - rho*rho)
      do t = 1, size(w0, 2)
         do p = 1, size(x)
            s = sqrt(var(p))
            s2dt = var(p)*dt
            x(p) = x(p) - 0.5_dp*s2dt + s*w0(p, t)
            qvar(p) = qvar(p) + s2dt
            var(p) = var(p) + kappa*(theta - var(p))*dt + s*volvol*(rho*w0(p, t) + rho_1*w1(p, t))
            var(p) = max(var(p), 1e-4_dp)
         end do
      end do
   end subroutine simulate_heston_with_increments

   !> terminal log-return, variance and integrated variance over ttm by Euler
   subroutine simulate_heston_x_vol_terminal(ttm, x, var, qvar, theta, kappa, rho, volvol, nb_steps_per_year, rng)
      real(dp), intent(in) :: ttm
      real(dp), intent(inout) :: x(:), var(:), qvar(:)
      real(dp), intent(in) :: theta, kappa, rho, volvol
      integer, intent(in), optional :: nb_steps_per_year
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: w0(:, :), w1(:, :)
      real(dp) :: dt
      integer :: steps, nspy
      nspy = 360
      if (present(nb_steps_per_year)) nspy = nb_steps_per_year
      call set_time_grid(ttm, nspy, steps, dt)
      allocate (w0(size(x), steps), w1(size(x), steps))
      call rng_normal(w0, rng)
      call rng_normal(w1, rng)
      w0 = sqrt(dt)*w0
      w1 = sqrt(dt)*w1
      call simulate_heston_with_increments(x, var, qvar, theta, kappa, rho, volvol, dt, w0, w1)
   end subroutine simulate_heston_x_vol_terminal

   !> Euler Monte Carlo chain prices and standard errors on one path set
   subroutine heston_mc_chain_pricer(chain, params, prices, stderrs, nb_path, variable_type, nb_steps_per_year, rng)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      integer, intent(in), optional :: nb_path, variable_type, nb_steps_per_year
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: x(:), var(:), qvar(:)
      real(dp) :: ttm0
      integer :: np_, i, m
      np_ = 100000
      if (present(nb_path)) np_ = nb_path
      x = [(0.0_dp, i=1, np_)]
      qvar = x
      var = [(params%v0, i=1, np_)]
      allocate (prices(chain%n_slices()), stderrs(chain%n_slices()))
      ttm0 = 0.0_dp
      do i = 1, chain%n_slices()
         call simulate_heston_x_vol_terminal(chain%ttms(i) - ttm0, x, var, qvar, params%theta, params%kappa, &
                                             params%rho, params%volvol, nb_steps_per_year, rng)
         ttm0 = chain%ttms(i)
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_mc_vars_payoff(x, qvar, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                     chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i), &
                                     variable_type)
      end do
   end subroutine heston_mc_chain_pricer

   !> one QE-M step (Andersen 2008, Secs. 3.2 and 4.3.2) in place, from independent
   !> standard normals z_var and z_spot; trapezoidal integrated variance
   subroutine qe_m_step(x, variance, integrated, theta, kappa, rho, xi, dt, z_var, z_spot)
      real(dp), intent(inout) :: x(:), variance(:), integrated(:)
      real(dp), intent(in) :: theta, kappa, rho, xi, dt, z_var(:), z_spot(:)
      real(dp) :: decay, loss, duration, kdt, drift_duration, bcoef, v, mean, next_v, area, increment
      real(dp) :: sd_over_xi, sd_ratio, psi, root_a_over_xi, root_a, center, z, scaled, twice_a_a, tilt
      real(dp) :: variance_over_mean, rate, positive, relative, survival, residual
      integer :: j
      decay = exp(-kappa*dt)
      loss = -expm1_(-kappa*dt)
      if (kappa == 0.0_dp) then
         duration = dt
      else
         duration = loss/kappa
      end if
      kdt = kappa*dt
      if (kdt < 1e-5_dp) then
         drift_duration = dt*kdt*(0.5_dp - kdt/6.0_dp + kdt*kdt/24.0_dp)
      else
         drift_duration = dt - duration
      end if
      bcoef = rho*(1.0_dp + 0.5_dp*kappa*dt) - 0.25_dp*rho**2*dt*xi
      do j = 1, size(variance)
         v = variance(j)
         mean = v*decay + theta*loss
         if (xi == 0.0_dp .or. mean == 0.0_dp) then
            next_v = mean
            area = v*duration + theta*drift_duration
            increment = -0.5_dp*area + sqrt(area)*z_spot(j)
         else
            sd_over_xi = sqrt(duration*(v*decay + 0.5_dp*theta*loss))
            sd_ratio = xi*sd_over_xi/mean
            if (sd_ratio <= sqrt(1.5_dp)) then
               psi = sd_ratio**2
               root_a_over_xi = sd_over_xi/sqrt(2.0_dp*mean*(1.0_dp + sqrt(1.0_dp - psi/2.0_dp)))
               root_a = xi*root_a_over_xi
               center = sqrt(max(0.0_dp, mean - root_a**2))
               z = z_var(j)
               next_v = (center + root_a*z)**2
               scaled = bcoef*root_a_over_xi
               twice_a_a = 2.0_dp*root_a*scaled
               if (twice_a_a >= 1.0_dp) error stop 'QE-M quadratic exponential moment diverges'
               tilt = scaled*(2.0_dp*center*z + root_a*(z*z - 1.0_dp))
               tilt = tilt + 0.5_dp*(log1p_(-twice_a_a) + twice_a_a)
               tilt = tilt - 2.0_dp*(center*scaled)**2/(1.0_dp - twice_a_a)
            else
               variance_over_mean = xi**2*duration*((v*decay + 0.5_dp*theta*loss)/mean)
               rate = 2.0_dp/(mean + variance_over_mean)
               if (.not. is_finite(rate) .or. rate <= 0.0_dp) error stop 'invalid QE-M mixture rate'
               positive = rate*mean
               relative = bcoef/(xi*rate)
               if (relative >= 1.0_dp) error stop 'QE-M mixture exponential moment diverges'
               survival = 0.5_dp*erfc(z_var(j)/sqrt2)
               next_v = 0.0_dp
               if (survival < positive) next_v = (log(positive) - log(survival))/rate
               tilt = bcoef*next_v/xi - log1p_(positive*relative/(1.0_dp - relative))
            end if
            area = 0.5_dp*dt*(v + next_v)
            residual = (1.0_dp - rho**2)*area
            increment = tilt - 0.5_dp*residual + sqrt(residual)*z_spot(j)
         end if
         x(j) = x(j) + increment
         integrated(j) = integrated(j) + area
         variance(j) = next_v
         if (.not. (is_finite(x(j)) .and. is_finite(next_v) .and. is_finite(integrated(j)))) &
            error stop 'nonfinite QE-M transition'
      end do
   end subroutine qe_m_step

   !> log(1+x) accurate for small x
   pure real(dp) function log1p_(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = 1.0_dp + x
      if (u == 1.0_dp) then
         log1p_ = x
      else
         log1p_ = log(u)*x/(u - 1.0_dp)
      end if
   end function log1p_

   !> exp(x)-1 accurate for small x
   pure real(dp) function expm1_(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = exp(x)
      if (u == 1.0_dp) then
         expm1_ = x
      else if (u - 1.0_dp == -1.0_dp) then
         expm1_ = -1.0_dp
      else
         expm1_ = (u - 1.0_dp)*x/log(u)
      end if
   end function expm1_

   !> zero-drift Heston paths on an observation grid starting at zero with a
   !> RandomState-equivalent generator (HestonModel.simulate_paths); mc_scheme 'euler'
   !> draws the W0 then W1 matrices per interval, 'qe_m' draws (z_var, z_spot) per step
   function heston_simulate_paths(params, observation_times, spot0, n_paths, steps_per_year, seed, mc_scheme) &
      result(paths)
      type(heston_params_t), intent(in) :: params
      real(dp), intent(in) :: observation_times(:), spot0
      integer, intent(in) :: n_paths, steps_per_year, seed
      character(len=*), intent(in), optional :: mc_scheme
      type(heston_paths_t) :: paths
      type(rng_t) :: rng
      real(dp), allocatable :: x(:), var(:), qvar(:), w0(:, :), w1(:, :), z(:, :)
      real(dp) :: dt
      integer :: nt, i, steps, s, p
      logical :: qe
      qe = .false.
      if (present(mc_scheme)) then
         select case (trim(mc_scheme))
         case ('qe_m')
            qe = .true.
         case ('euler')
            qe = .false.
         case default
            error stop "mc_scheme must be 'euler' or 'qe_m'"
         end select
      end if
      nt = size(observation_times)
      if (observation_times(1) /= 0.0_dp) error stop 'observation_times must begin at zero'
      if (nt > 1) then
         if (any(observation_times(2:) - observation_times(:nt - 1) <= 0.0_dp)) &
            error stop 'observation_times must strictly increase'
      end if
      call rng%seed(seed)
      paths%observation_times = observation_times
      allocate (paths%log_returns(n_paths, nt), paths%variance(n_paths, nt), paths%quadratic_variance(n_paths, nt))
      paths%log_returns(:, 1) = 0.0_dp
      paths%variance(:, 1) = params%v0
      paths%quadratic_variance(:, 1) = 0.0_dp
      do i = 2, nt
         call set_time_grid(observation_times(i) - observation_times(i - 1), steps_per_year, steps, dt)
         x = paths%log_returns(:, i - 1)
         var = paths%variance(:, i - 1)
         qvar = paths%quadratic_variance(:, i - 1)
         if (qe) then
            allocate (z(n_paths, 2))
            do s = 1, steps
               call rng_normal(z, rng)   ! standard_normal((2, count)): z_var row then z_spot row
               call qe_m_step(x, var, qvar, params%theta, params%kappa, params%rho, params%volvol, dt, z(:, 1), z(:, 2))
            end do
            deallocate (z)
         else
            allocate (w0(n_paths, steps), w1(n_paths, steps))
            call rng_normal(w0, rng)
            call rng_normal(w1, rng)
            w0 = sqrt(dt)*w0; w1 = sqrt(dt)*w1
            call simulate_heston_with_increments(x, var, qvar, params%theta, params%kappa, params%rho, &
                                                 params%volvol, dt, w0, w1)
            deallocate (w0, w1)
         end if
         paths%log_returns(:, i) = x
         paths%variance(:, i) = var
         paths%quadratic_variance(:, i) = qvar
      end do
      paths%assets = spot0*exp(paths%log_returns)
      paths%sigma = sqrt(paths%variance)
      paths%failed_path_count = 0
      do p = 1, n_paths
         if (.not. all(is_finite(paths%assets(p, :))) .or. any(paths%assets(p, :) <= 0.0_dp) .or. &
             any(paths%variance(p, :) < 0.0_dp) .or. any(paths%quadratic_variance(p, :) < 0.0_dp)) &
            paths%failed_path_count = paths%failed_path_count + 1
      end do
   end function heston_simulate_paths

   !> QE-M chain prices from raw (not recentred) sample means on one path set
   subroutine heston_qe_m_chain_pricer(chain, params, prices, stderrs, nb_path, seed, steps_per_year)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      integer, intent(in) :: nb_path, seed
      integer, intent(in), optional :: steps_per_year
      type(heston_paths_t) :: paths
      real(dp), allocatable :: zero(:)
      integer :: spy, i, m
      spy = 360
      if (present(steps_per_year)) spy = steps_per_year
      paths = heston_simulate_paths(params, [0.0_dp, chain%ttms], 1.0_dp, nb_path, spy, seed, 'qe_m')
      allocate (zero(nb_path))
      zero = 0.0_dp
      allocate (prices(chain%n_slices()), stderrs(chain%n_slices()))
      do i = 1, chain%n_slices()
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_conditional_mc_payoff(paths%log_returns(:, i + 1), zero, chain%forwards(i), &
                                            chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, prices(i)%v, &
                                            stderrs(i)%v, chain%discfactors(i))
      end do
   end subroutine heston_qe_m_chain_pricer

   function heston_objective_f(self, x) result(loss)
      class(heston_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: loss
      type(vec_t), allocatable :: vols(:)
      real(dp), allocatable :: resid(:)
      vols = heston_compute_model_ivols_for_chain(self%chain, heston_params(x(1), x(2), x(3), x(4), x(5)))
      resid = self%weights*(flatten(vols) - self%market_vols)**2
      loss = sum(resid, mask=is_finite(resid))   ! numpy.nansum
   end function heston_objective_f

   !> Feller condition 2 kappa theta - volvol^2 >= 0
   function heston_objective_c(self, x) result(cx)
      class(heston_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: cx(:)
      cx = [2.0_dp*x(3)*x(2) - x(5)*x(5)]
   end function heston_objective_c

   !> fit (v0, theta, kappa, rho, volvol) to vega-weighted mid IVs under the Feller constraint
   function heston_calibrate_model_params_to_chain(chain, params0, is_vega_weighted, is_unit_ttm_vega, verbose, &
                                                   istat, fourier) result(fitted)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in), optional :: params0
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, verbose
      integer, intent(out), optional :: istat
      type(fourier_settings_t), intent(in), optional :: fourier   !< controlled calibration (Python fourier={})
      type(heston_params_t) :: fitted
      type(heston_objective_t), target :: obj
      type(heston_fourier_model_t), target :: fmodel
      type(fourier_calibration_t) :: fcal
      character(len=:), allocatable :: fmsg
      logical :: okf
      type(vec_t), allocatable :: vegas(:)
      real(dp) :: x(5), lb(5), ub(5)
      logical :: vw, uv
      integer :: i, ist
      vw = .true.; uv = .false.
      if (present(is_vega_weighted)) vw = is_vega_weighted
      if (present(is_unit_ttm_vega)) uv = is_unit_ttm_vega
      if (present(params0)) then
         x = [params0%v0, params0%theta, params0%kappa, params0%rho, params0%volvol]
      else
         x = [0.1_dp, 0.1_dp, 2.0_dp, -0.2_dp, 1.0_dp]
      end if
      lb = [0.01_dp, 0.01_dp, 0.1_dp, -0.99_dp, 0.1_dp]
      ub = [2.0_dp, 2.0_dp, 30.0_dp, 0.99_dp, 5.0_dp]
      obj%chain = chain
      obj%market_vols = flatten(chain%get_mid_vols())
      if (vw) then
         vegas = chain%get_chain_vegas(uv)
         do i = 1, size(vegas)
            vegas(i)%v = vegas(i)%v/sum(vegas(i)%v)
         end do
         obj%weights = flatten(vegas)
      else
         allocate (obj%weights(size(obj%market_vols)))
         obj%weights = 1.0_dp
      end if
      obj%n_constraints = 1
      if (present(fourier)) then
         fmodel%n_constraints = 1
         call fcal%init(chain, obj%market_vols, obj%weights, fourier, fmodel)
         call fcal%fit(x, lb, ub, [1, 2], x, okf, fmsg, use_gradient=.false., penalize_trials=.false., &
                       verbose=verbose, istat=ist)
         if (present(istat)) then
            istat = ist
            if (.not. okf .and. ist == 0) istat = -1
         end if
         if (.not. okf) then
            write (*, '(a)') 'Heston controlled calibration failed: '//fmsg
            if (.not. present(istat)) error stop 1
         end if
         fitted = heston_params(x(1), x(2), x(3), x(4), x(5))
         return
      end if
      call minimize_slsqp(obj, x, lb, ub, ist, verbose=verbose)
      if (present(istat)) then
         istat = ist
      else if (ist /= 0) then
         write (*, '(a,i0)') 'warning: Heston calibration: SLSQP exit mode ', ist
      end if
      fitted = heston_params(x(1), x(2), x(3), x(4), x(5))
   end function heston_calibrate_model_params_to_chain

   !> right-hand side of the Heston Riccati system for the fallback integration
   subroutine riccati_rhs(self, t, y, dydt)
      class(heston_riccati_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      dydt(1) = self%kappa*self%theta*y(2)
      dydt(2) = 0.5_dp*self%volvol2*y(2)*y(2) - self%linear*y(2) + self%constant
   end subroutine riccati_rhs

   !> log E[exp(-phi X_t - psi I_t)] under Q_MMA from time zero (HestonModel.log_mgf_grid):
   !> the closed form where it is well conditioned, an exact limit for zero vol-of-vol,
   !> and an adaptive Riccati solve near cancellation or repeated roots
   subroutine heston_log_mgf_grid(params, ttm, phi_grid, log_mgf, ok, psi_grid)
      type(heston_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      complex(dp), intent(in) :: phi_grid(:)
      complex(dp), intent(out) :: log_mgf(:)
      logical, intent(out) :: ok
      complex(dp), intent(in), optional :: psi_grid(:)
      complex(dp), dimension(size(phi_grid)) :: intercept, loading
      call heston_affine_coefficients(params, ttm, phi_grid, intercept, loading, ok, psi_grid)
      if (.not. ok) return
      log_mgf = intercept + params%v0*loading
      if (.not. all(is_finite(real(log_mgf))) .or. .not. all(is_finite(aimag(log_mgf)))) ok = .false.
   end subroutine heston_log_mgf_grid

   !> exact affine coefficients A, B in log M = A + B v0 (HestonModel._affine_coefficients);
   !> ok = .false. if the fallback Riccati integration fails
   subroutine heston_affine_coefficients(params, ttm, phi_grid, intercept, loading, ok, psi_grid)
      type(heston_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      complex(dp), intent(in) :: phi_grid(:)
      complex(dp), intent(out) :: intercept(:), loading(:)
      logical, intent(out) :: ok
      complex(dp), intent(in), optional :: psi_grid(:)
      complex(dp), dimension(size(phi_grid)) :: psi, b0, b1
      complex(dp) :: zeta, disc, plus_term, minus_term, denom, a_t(1), b_t(1), lm(1), y(2)
      real(dp) :: volvol2, kt, duration, drift_duration, diffusion_scale, drift_scale, denom_scale
      logical :: fallback, okr
      type(heston_riccati_t) :: sys
      integer :: j
      ok = .true.
      psi = (0.0_dp, 0.0_dp)
      if (present(psi_grid)) psi = psi_grid
      intercept = (0.0_dp, 0.0_dp); loading = (0.0_dp, 0.0_dp)
      if (ttm == 0.0_dp) return
      b0 = 0.5_dp*phi_grid*(phi_grid + 1.0_dp) - psi
      if (params%volvol == 0.0_dp) then
         kt = params%kappa*ttm
         if (kt == 0.0_dp) then
            duration = ttm
         else
            duration = -expm1_(-kt)/params%kappa
         end if
         if (kt < 1e-5_dp) then
            drift_duration = ttm*kt*(0.5_dp - kt/6.0_dp + kt**2/24.0_dp)
         else
            drift_duration = ttm - duration
         end if
         intercept = b0*(params%theta*drift_duration)
         loading = b0*duration
         return
      end if
      volvol2 = params%volvol**2
      b1 = params%kappa + params%rho*params%volvol*phi_grid
      do j = 1, size(phi_grid)
         if (b0(j) == (0.0_dp, 0.0_dp)) cycle
         diffusion_scale = 2.0_dp*volvol2*abs(b0(j))
         drift_scale = abs(b1(j))**2
         disc = b1(j)*b1(j) - 2.0_dp*volvol2*b0(j)
         zeta = sqrt(disc)
         plus_term = (zeta - b1(j))*exp(-zeta*ttm)
         minus_term = b1(j) + zeta
         denom = plus_term + minus_term
         denom_scale = max(abs(plus_term) + abs(minus_term), tiny(1.0_dp))
         fallback = diffusion_scale <= 1.0e-6_dp*drift_scale .or. abs(zeta*ttm) <= 1.0e-4_dp .or. &
                    abs(disc) <= 1.0e-8_dp*(drift_scale + diffusion_scale) .or. &
                    abs(denom) <= 1.0e-8_dp*denom_scale .or. .not. (is_finite(real(denom)) .and. is_finite(aimag(denom)))
         if (.not. fallback) then
            a_t = (0.0_dp, 0.0_dp); b_t = (0.0_dp, 0.0_dp)
            call compute_heston_mgf_grid(0.0_dp, params%theta, params%kappa, params%volvol, params%rho, ttm, &
                                         phi_grid(j:j), psi(j:j), lm, a_t, b_t)
            if (is_finite(real(a_t(1))) .and. is_finite(aimag(a_t(1))) .and. is_finite(real(b_t(1))) .and. &
                is_finite(aimag(b_t(1)))) then
               intercept(j) = a_t(1); loading(j) = b_t(1)
               cycle
            end if
         end if
         sys%kappa = params%kappa; sys%theta = params%theta; sys%volvol2 = volvol2
         sys%constant = b0(j); sys%linear = b1(j)
         y = (0.0_dp, 0.0_dp)
         call solve_rk45(sys, 0.0_dp, ttm, y, okr, rtol=1.0e-11_dp, atol=1.0e-13_dp)
         if (.not. okr) then
            ok = .false.
            return
         end if
         intercept(j) = y(1); loading(j) = y(2)
      end do
   end subroutine heston_affine_coefficients

   !> batched log transforms for one or more expiries (rows), each from time zero
   subroutine heston_transform_log_mgfs(self, phi, values, ok, msg)
      class(heston_transform_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      integer :: s, i, r
      allocate (values(size(self%scenarios)*size(self%ttms), size(phi)))
      msg = ''
      r = 0
      do s = 1, size(self%scenarios)
         do i = 1, size(self%ttms)
            r = r + 1
            call heston_log_mgf_grid(self%scenarios(s), self%ttms(i), phi, values(r, :), ok)
            if (.not. ok) then
               msg = 'Heston transform is not finite on the requested grid'
               return
            end if
         end do
      end do
   end subroutine heston_transform_log_mgfs

   !> controlled Fourier prices: each expiry from time zero on its own adaptive grid
   !> (_controlled_heston_chain); stops with the quadrature message on failure
   function heston_controlled_chain_pricer(params, chain, settings) result(prices)
      type(heston_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      type(fourier_settings_t), intent(in) :: settings
      type(vec_t), allocatable :: prices(:)
      type(heston_transform_t) :: tr
      type(fourier_plan_t) :: plan
      type(quadrature_diagnostics_t) :: diag
      character(len=:), allocatable :: msg
      logical :: ok
      integer :: i
      allocate (prices(chain%n_slices()))
      tr%scenarios = [params]
      do i = 1, chain%n_slices()
         tr%ttms = [chain%ttms(i)]
         call integrate_vanilla_slice(tr, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                      chain%optiontypes_ttms(i)%v, chain%discfactors(i), .true., settings, plan, &
                                      prices(i)%v, diag, ok, msg)
         if (.not. ok) then
            write (*, '(a)') 'Heston controlled Fourier pricing failed: '//msg
            error stop 1
         end if
      end do
   end function heston_controlled_chain_pricer

   subroutine heston_model_transform(self, vector, ttms, phi, values, ok, msg)
      class(heston_fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:), ttms(:)
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      integer :: i
      allocate (values(size(ttms), size(phi)))
      msg = ''
      do i = 1, size(ttms)
         call heston_log_mgf_grid(heston_params(vector(1), vector(2), vector(3), vector(4), vector(5)), ttms(i), &
                                  phi, values(i, :), ok)
         if (.not. ok) then
            msg = 'Heston transform is not finite on the requested grid'
            return
         end if
      end do
   end subroutine heston_model_transform

   !> Feller condition 2 kappa theta - volvol^2 >= 0
   function heston_model_constraints(self, vector) result(c)
      class(heston_fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:)
      real(dp), allocatable :: c(:)
      c = [2.0_dp*vector(3)*vector(2) - vector(5)*vector(5)]
   end function heston_model_constraints

   subroutine heston_prepared_coefficients(self, phi, ttms, values, ok, msg)
      class(heston_prepared_model_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      real(dp), intent(in) :: ttms(:)
      complex(dp), allocatable, intent(out) :: values(:, :, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      integer :: i
      allocate (values(size(ttms), size(phi), 2))
      msg = ''
      do i = 1, size(ttms)
         call heston_affine_coefficients(self%params, ttms(i), phi, values(i, :, 1), values(i, :, 2), ok)
         if (.not. ok) then
            msg = 'Heston transform is not finite on the requested grid'
            return
         end if
      end do
   end subroutine heston_prepared_coefficients

   subroutine heston_prepared_basis(self, state, n_terms, basis, dbasis)
      class(heston_prepared_model_t), intent(in) :: self
      real(dp), intent(in) :: state
      integer, intent(in) :: n_terms
      complex(dp), intent(out) :: basis(n_terms), dbasis(n_terms)
      basis = [cmplx(1.0_dp, 0.0_dp, dp), cmplx(state, 0.0_dp, dp)]
      dbasis = [cmplx(0.0_dp, 0.0_dp, dp), cmplx(1.0_dp, 0.0_dp, dp)]
   end subroutine heston_prepared_basis

   !> reusable controlled grid for money-market European calls and puts
   !> (HestonPricer.prepare_fourier): snapshots the dynamics; the saved affine coefficients
   !> price initial-variance scenarios (state = v0) and give d premium/d v0 and forward greeks.
   !> The default first panel is [0, 1] as for a fresh controlled Heston slice.
   subroutine heston_prepare_fourier(chain, params, grid, ok, msg, fourier)
      type(option_chain_t), intent(in) :: chain
      type(heston_params_t), intent(in) :: params
      type(prepared_fourier_grid_t), intent(out) :: grid
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_settings_t), intent(in), optional :: fourier
      type(heston_prepared_model_t) :: model
      type(fourier_settings_t) :: controls
      if (present(fourier)) controls = fourier
      if (controls%initial_cutoff < 0.0_dp) controls%initial_cutoff = 1.0_dp
      model%params = params
      call grid%prepare(model, chain, .true., controls, params%v0, 2, 1, ok, msg)
   end subroutine heston_prepare_fourier

   !> crude short-maturity adjustment of v0
   pure real(dp) function heston_v0_implied(v0, volvol, ttm)
      real(dp), intent(in) :: v0, volvol, ttm
      heston_v0_implied = v0 - volvol*volvol*ttm/8.0_dp
   end function heston_v0_implied

end module svm_heston
