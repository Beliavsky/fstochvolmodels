!> Hawkes jump-diffusion: log-returns with a diffusion and two shifted-exponential jump
!> streams (positive and negative) whose intensities are self- and cross-exciting Hawkes
!> processes. The model is affine, so the MGF of log-returns solves a Riccati system and
!> options are valued by Fourier inversion; an optional risk-premia gamma prices under an
!> Esscher-type kernel.
!>
!> Translates models/hawkes_jd/{params,transforms}.py and pricers/hawkes_jd_pricer.py.
!> The Riccati system is integrated by svm_ode, which reproduces scipy's RK45 steps with
!> its default tolerances; the Monte Carlo draws use svm_random, which reproduces
!> numpy.random.RandomState, so seeded paths match the Python simulation.
!>
!> F. Liu, N. Packham and A. Sepp (2025), Jump risk premia in the presence of clustered
!> jumps, arXiv:2510.21297.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_hawkes_jd
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, flatten, set_time_grid
   use svm_option_chain, only: option_chain_t
   use svm_ode, only: ode_system_t, solve_rk45
   use svm_mgf_pricer, only: get_phi_grid, legacy_pricer_weights, vanilla_slice_pricer_with_mgf_grid
   use svm_mc_payoffs, only: compute_mc_vars_payoff
   use svm_random, only: rng_t, global_rng
   use svm_optimize, only: objective_t, minimize_slsqp
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
   integer, parameter, public :: HAWKES_MAX_PHI = 500

   !> HawkesJDParams (annualized, close to BTC daily estimates); has_gamma selects the
   !> risk-premia kernel with risk_premia_gamma
   type, public :: hawkes_jd_params_t
      real(dp) :: mu = 0.0_dp
      real(dp) :: sigma = 0.45_dp
      real(dp) :: shift_p = 0.06_dp, mean_p = 0.03_dp
      real(dp) :: shift_m = -0.06_dp, mean_m = -0.03_dp
      real(dp) :: lambda_p = 6.55_dp, theta_p = 6.55_dp, kappa_p = 22.29_dp
      real(dp) :: beta1_p = 76.0_dp, beta2_p = -67.58_dp
      real(dp) :: lambda_m = 8.50_dp, theta_m = 8.50_dp, kappa_m = 29.0_dp
      real(dp) :: beta1_m = 104.55_dp, beta2_m = -109.6_dp
      logical :: has_gamma = .false.
      real(dp) :: risk_premia_gamma = 0.0_dp
   contains
      procedure :: compensator_p => hp_compensator_p
      procedure :: compensator_m => hp_compensator_m
      procedure :: exp_jump_p => hp_exp_jump_p
      procedure :: exp_jump_m => hp_exp_jump_m
      procedure :: jumps_var_p => hp_jumps_var_p
      procedure :: jumps_var_m => hp_jumps_var_m
      procedure :: jump1_cond => hp_jump1_cond
      procedure :: jump2_cond => hp_jump2_cond
   end type hawkes_jd_params_t

   !> Riccati right-hand side for one transform pair (phi, psi)
   type, extends(ode_system_t) :: hawkes_riccati_t
      type(hawkes_jd_params_t) :: p
      complex(dp) :: phi = (0.0_dp, 0.0_dp), psi = (0.0_dp, 0.0_dp)
   contains
      procedure :: rhs => hawkes_rhs
   end type hawkes_riccati_t

   type, extends(objective_t) :: hawkes_objective_t
      type(option_chain_t) :: chain
      type(hawkes_jd_params_t) :: p0
      real(dp), allocatable :: market_vols(:), weights(:)
      logical :: gamma_fit = .false.
      real(dp) :: gamma_scaler = 8.0_dp
   contains
      procedure :: f => hawkes_objective_f
      procedure :: c => hawkes_objective_c
   end type hawkes_objective_t

   public :: hawkes_set_vol_scaler, compute_hawkes_a_mgf_grid, hawkesjd_chain_pricer
   public :: hawkesjd_chain_pricer_with_risk_premia, hawkesjd_forwards_under_risk_kernel
   public :: slice_pricer_with_mgf_grid_with_gamma, hawkes_price_chain, hawkes_compute_model_ivols_for_chain
   public :: hawkes_calibrate_model_params_to_chain, hawkes_calibrate_risk_premia_gamma_to_chain
   public :: simulate_hawkesjd_terminal, hawkesjd_mc_chain_pricer

contains

   ! ---------------------------------------------------------------- parameters

   pure real(dp) function hp_compensator_p(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_compensator_p = exp(self%shift_p)/(1.0_dp - self%mean_p) - 1.0_dp
   end function hp_compensator_p

   pure real(dp) function hp_compensator_m(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_compensator_m = exp(self%shift_m)/(1.0_dp - self%mean_m) - 1.0_dp
   end function hp_compensator_m

   pure real(dp) function hp_exp_jump_p(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_exp_jump_p = self%shift_p + self%mean_p
   end function hp_exp_jump_p

   pure real(dp) function hp_exp_jump_m(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_exp_jump_m = self%shift_m + self%mean_m
   end function hp_exp_jump_m

   pure real(dp) function hp_jumps_var_p(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_jumps_var_p = self%shift_p**2 + self%mean_p**2
   end function hp_jumps_var_p

   pure real(dp) function hp_jumps_var_m(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_jumps_var_m = self%shift_m**2 + self%mean_m**2
   end function hp_jumps_var_m

   !> stationarity margin of the positive-jump intensity
   pure real(dp) function hp_jump1_cond(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_jump1_cond = self%kappa_p - self%beta1_p*self%exp_jump_p() - self%beta2_p*self%exp_jump_m()
   end function hp_jump1_cond

   !> stationarity margin of the negative-jump intensity
   pure real(dp) function hp_jump2_cond(self)
      class(hawkes_jd_params_t), intent(in) :: self
      hp_jump2_cond = self%kappa_m - self%beta2_m*self%exp_jump_m() - self%beta1_m*self%exp_jump_p()
   end function hp_jump2_cond

   ! ---------------------------------------------------------------- transforms

   subroutine hawkes_rhs(self, t, y, dydt)
      class(hawkes_riccati_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      complex(dp) :: j_p, j_m, z
      associate (p => self%p)
         z = self%phi - p%beta1_p*y(2) - p%beta1_m*y(3)
         j_p = exp(-p%shift_p*z)/(1.0_dp + p%mean_p*z) - 1.0_dp
         z = self%phi - p%beta2_p*y(2) - p%beta2_m*y(3)
         j_m = exp(-p%shift_m*z)/(1.0_dp + p%mean_m*z) - 1.0_dp
         dydt(1) = p%kappa_p*p%theta_p*y(2) + p%kappa_m*p%theta_m*y(3) + &
                   p%sigma**2*(0.5_dp*(self%phi + 1.0_dp)*self%phi - self%psi)
         dydt(2) = j_p - p%kappa_p*y(2) + p%compensator_p()*self%phi
         dydt(3) = j_m - p%kappa_m*y(3) + p%compensator_m()*self%phi
      end associate
   end subroutine hawkes_rhs

   !> solve the Riccati system over ttm from a_t (updated in place, shape (n, 3)) and return
   !> the log MGF a0 + a1 lambda_p + a2 lambda_m (compute_hawkes_a_mgf_grid)
   function compute_hawkes_a_mgf_grid(ttm, phi_grid, params, a_t, psi_grid) result(log_mgf)
      real(dp), intent(in) :: ttm
      complex(dp), intent(in) :: phi_grid(:)
      type(hawkes_jd_params_t), intent(in) :: params
      complex(dp), intent(inout) :: a_t(:, :)
      complex(dp), intent(in), optional :: psi_grid(:)
      complex(dp) :: log_mgf(size(phi_grid))
      type(hawkes_riccati_t) :: sys
      complex(dp) :: y(3)
      logical :: ok
      integer :: i
      sys%p = params
      do i = 1, size(phi_grid)
         sys%phi = phi_grid(i)
         sys%psi = (0.0_dp, 0.0_dp)
         if (present(psi_grid)) sys%psi = psi_grid(i)
         y = a_t(i, :)
         call solve_rk45(sys, 0.0_dp, ttm, y, ok)
         a_t(i, :) = y
         log_mgf(i) = y(1) + y(2)*params%lambda_p + y(3)*params%lambda_m
      end do
   end function compute_hawkes_a_mgf_grid

   !> transform grid scale from the diffusion vol and the shortest maturity
   pure real(dp) function hawkes_set_vol_scaler(sigma0, ttm) result(s)
      real(dp), intent(in) :: sigma0, ttm
      s = min(max(sigma0, 0.2_dp), 0.5_dp)*sqrt(min(ttm, 1.0_dp/12.0_dp))
   end function hawkes_set_vol_scaler

   ! ---------------------------------------------------------------- pricing

   !> Fourier chain prices without risk premia, propagating the Riccati state across expiries
   function hawkesjd_chain_pricer(params, chain, is_spot_measure, vol_scaler) result(prices)
      type(hawkes_jd_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      logical, intent(in), optional :: is_spot_measure
      real(dp), intent(in), optional :: vol_scaler
      type(vec_t), allocatable :: prices(:)
      complex(dp), allocatable :: phi_grid(:), a_t(:, :), log_mgf(:)
      real(dp) :: vs, ttm0
      logical :: spot
      integer :: i
      spot = .true.
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = hawkes_set_vol_scaler(params%sigma, minval(chain%ttms))
      end if
      phi_grid = get_phi_grid(.true., HAWKES_MAX_PHI, vs)
      allocate (a_t(size(phi_grid), 3), prices(size(chain%ttms)))
      a_t = (0.0_dp, 0.0_dp)
      ttm0 = 0.0_dp
      do i = 1, size(chain%ttms)
         log_mgf = compute_hawkes_a_mgf_grid(chain%ttms(i) - ttm0, phi_grid, params, a_t)
         allocate (prices(i)%v(size(chain%strikes_ttms(i)%v)))
         prices(i)%v = vanilla_slice_pricer_with_mgf_grid(log_mgf, phi_grid, chain%forwards(i), chain%strikes_ttms(i)%v, &
                                                          chain%optiontypes_ttms(i)%v, chain%discfactors(i), spot)
         ttm0 = chain%ttms(i)
      end do
   end function hawkesjd_chain_pricer

   !> normalizers 1/E[exp(-gamma X)] and forwards F E[exp((1 - gamma) X)] / E[exp(-gamma X)]
   !> under the risk kernel, each from a fresh solve over the full maturity
   subroutine hawkesjd_forwards_under_risk_kernel(params, risk_premia_gamma, chain, normalizers, gamma_forwards)
      type(hawkes_jd_params_t), intent(in) :: params
      real(dp), intent(in) :: risk_premia_gamma
      type(option_chain_t), intent(in) :: chain
      real(dp), allocatable, intent(out) :: normalizers(:), gamma_forwards(:)
      complex(dp) :: a(1, 3), lm0(1), lm1(1)
      integer :: i
      allocate (normalizers(size(chain%ttms)), gamma_forwards(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         a = (0.0_dp, 0.0_dp)
         lm0 = compute_hawkes_a_mgf_grid(chain%ttms(i), [cmplx(-risk_premia_gamma, 0.0_dp, dp)], params, a)
         a = (0.0_dp, 0.0_dp)
         lm1 = compute_hawkes_a_mgf_grid(chain%ttms(i), [cmplx(-risk_premia_gamma - 1.0_dp, 0.0_dp, dp)], params, a)
         normalizers(i) = 1.0_dp/exp(real(lm0(1), dp))
         gamma_forwards(i) = chain%forwards(i)*exp(real(lm1(1), dp))*normalizers(i)
      end do
   end subroutine hawkesjd_forwards_under_risk_kernel

   !> slice prices under the risk kernel (slice_pricer_with_mgf_grid_with_gamma); as in
   !> Python the discount factor is not applied
   function slice_pricer_with_mgf_grid_with_gamma(log_mgf_grid, phi_grid, risk_premia_gamma, forward, normalizer, &
                                                  gamma_forward, strikes, optiontypes, is_spot_measure) result(prices)
      complex(dp), intent(in) :: log_mgf_grid(:), phi_grid(:)
      real(dp), intent(in) :: risk_premia_gamma, forward, normalizer, gamma_forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      logical, intent(in), optional :: is_spot_measure
      real(dp) :: prices(size(strikes))
      real(dp) :: w(size(phi_grid)), p(size(phi_grid)), x, capped, term, gamma_strike
      complex(dp) :: p_payoff(size(phi_grid))
      logical :: spot
      integer :: i, j
      spot = .true.
      if (present(is_spot_measure)) spot = is_spot_measure
      p = aimag(phi_grid)
      w = legacy_pricer_weights(phi_grid)
      if (all(abs(real(phi_grid, dp) - (0.5_dp + risk_premia_gamma)) < 1e-10_dp)) then
         p_payoff = cmplx((w/pi)/(p*p + 0.25_dp), 0.0_dp, dp)
      else if (spot) then
         p_payoff = -(w/pi)/((phi_grid + risk_premia_gamma + 1.0_dp)*(phi_grid + risk_premia_gamma))
      else
         p_payoff = -(w/pi)/((phi_grid - 1.0_dp)*phi_grid)
      end if
      if (.not. spot) error stop 'slice_pricer_with_mgf_grid_with_gamma: inverse measure not implemented'
      do i = 1, size(strikes)
         x = log(forward/strikes(i))
         gamma_strike = strikes(i)**(1.0_dp + risk_premia_gamma)
         capped = 0.0_dp
         do j = 1, size(phi_grid)
            term = real(p_payoff(j)*exp(-x*phi_grid(j) + log_mgf_grid(j)), dp)
            if (is_finite(term)) capped = capped + term   ! numpy.nansum
         end do
         select case (trim(optiontypes(i)))
         case ('C')
            prices(i) = gamma_forward - normalizer*gamma_strike*capped
         case ('P')
            prices(i) = strikes(i) - normalizer*gamma_strike*capped
         case default
            error stop 'slice_pricer_with_mgf_grid_with_gamma: option type not implemented'
         end select
      end do
   end function slice_pricer_with_mgf_grid_with_gamma

   !> chain prices under the risk kernel exp(-gamma X)
   function hawkesjd_chain_pricer_with_risk_premia(params, chain, is_spot_measure, vol_scaler) result(prices)
      type(hawkes_jd_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      logical, intent(in), optional :: is_spot_measure
      real(dp), intent(in), optional :: vol_scaler
      type(vec_t), allocatable :: prices(:)
      complex(dp), allocatable :: phi_grid(:), a_t(:, :), log_mgf(:)
      real(dp), allocatable :: normalizers(:), gamma_forwards(:)
      real(dp) :: vs, ttm0, g
      integer :: i
      g = params%risk_premia_gamma
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = hawkes_set_vol_scaler(params%sigma, minval(chain%ttms))
      end if
      call hawkesjd_forwards_under_risk_kernel(params, g, chain, normalizers, gamma_forwards)
      phi_grid = get_phi_grid(.true., HAWKES_MAX_PHI, vs, real_phi=-0.5_dp - g)
      allocate (a_t(size(phi_grid), 3), prices(size(chain%ttms)))
      a_t = (0.0_dp, 0.0_dp)
      ttm0 = 0.0_dp
      do i = 1, size(chain%ttms)
         log_mgf = compute_hawkes_a_mgf_grid(chain%ttms(i) - ttm0, phi_grid, params, a_t)
         allocate (prices(i)%v(size(chain%strikes_ttms(i)%v)))
         prices(i)%v = slice_pricer_with_mgf_grid_with_gamma(log_mgf, phi_grid, g, chain%forwards(i), normalizers(i), &
                                                             gamma_forwards(i), chain%strikes_ttms(i)%v, &
                                                             chain%optiontypes_ttms(i)%v, is_spot_measure)
         ttm0 = chain%ttms(i)
      end do
   end function hawkesjd_chain_pricer_with_risk_premia

   !> HawkesJDPricer.price_chain: with or without the risk-premia kernel
   function hawkes_price_chain(chain, params, is_spot_measure) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(hawkes_jd_params_t), intent(in) :: params
      logical, intent(in), optional :: is_spot_measure
      type(vec_t), allocatable :: prices(:)
      if (params%has_gamma) then
         prices = hawkesjd_chain_pricer_with_risk_premia(params, chain, is_spot_measure)
      else
         prices = hawkesjd_chain_pricer(params, chain, is_spot_measure)
      end if
   end function hawkes_price_chain

   !> Black implied vols, against the risk-kernel forwards when gamma is set
   function hawkes_compute_model_ivols_for_chain(chain, params) result(ivols)
      type(option_chain_t), intent(in) :: chain
      type(hawkes_jd_params_t), intent(in) :: params
      type(vec_t), allocatable :: ivols(:), prices(:)
      real(dp), allocatable :: normalizers(:), forwards(:)
      prices = hawkes_price_chain(chain, params)
      if (params%has_gamma) then
         call hawkesjd_forwards_under_risk_kernel(params, params%risk_premia_gamma, chain, normalizers, forwards)
         ivols = chain%compute_model_ivols_from_chain_data(prices, forwards)
      else
         ivols = chain%compute_model_ivols_from_chain_data(prices)
      end if
   end function hawkes_compute_model_ivols_for_chain

   ! ---------------------------------------------------------------- calibration

   !> (sigma, mean_p, mean_m, theta_p, theta_m, kappa, beta_p, beta_m) with fixed shifts and
   !> initial intensities, or (sigma, gamma / gamma_scaler) for the risk-premia fit
   type(hawkes_jd_params_t) function unpack_pars(self, x) result(p)
      class(hawkes_objective_t), intent(in) :: self
      real(dp), intent(in) :: x(:)
      p = self%p0
      if (self%gamma_fit) then
         p%sigma = x(1)
         p%has_gamma = .true.
         p%risk_premia_gamma = self%gamma_scaler*x(2)
         return
      end if
      p%mu = 0.0_dp
      p%sigma = x(1)
      p%mean_p = x(2)
      p%mean_m = x(3)
      p%theta_p = x(4)
      p%theta_m = x(5)
      p%kappa_p = x(6)
      p%kappa_m = x(6)
      p%beta1_p = x(7)
      p%beta2_p = -x(7)
      p%beta1_m = x(8)
      p%beta2_m = -x(8)
      p%has_gamma = .false.
   end function unpack_pars

   function hawkes_objective_f(self, x) result(loss)
      class(hawkes_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: loss
      real(dp), allocatable :: resid(:)
      self%n_evals = self%n_evals + 1
      resid = self%weights*(flatten(hawkes_compute_model_ivols_for_chain(self%chain, unpack_pars(self, x))) - &
                            self%market_vols)**2
      loss = sum(resid, mask=is_finite(resid))   ! numpy.nansum
   end function hawkes_objective_f

   function hawkes_objective_c(self, x) result(cx)
      class(hawkes_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: cx(:)
      type(hawkes_jd_params_t) :: p
      p = unpack_pars(self, x)
      cx = [p%jump1_cond() + p%jump2_cond()]
   end function hawkes_objective_c

   subroutine set_weights(obj, chain, is_vega_weighted, is_unit_ttm_vega, scale)
      type(hawkes_objective_t), intent(inout) :: obj
      type(option_chain_t), intent(in) :: chain
      logical, intent(in) :: is_vega_weighted, is_unit_ttm_vega
      real(dp), intent(in) :: scale
      type(vec_t), allocatable :: vegas(:)
      integer :: i
      obj%chain = chain
      obj%market_vols = flatten(chain%get_mid_vols())
      if (is_vega_weighted) then
         vegas = chain%get_chain_vegas(is_unit_ttm_vega)
         do i = 1, size(vegas)
            vegas(i)%v = vegas(i)%v/sum(vegas(i)%v)
         end do
         obj%weights = scale*flatten(vegas)
      else
         allocate (obj%weights(size(obj%market_vols)))
         obj%weights = scale
      end if
   end subroutine set_weights

   !> fit sigma, jump means, intensity levels, a common kappa and symmetric excitations under
   !> the stationarity constraint jump1_cond + jump2_cond >= 0 (SLSQP, ftol 1e-8)
   function hawkes_calibrate_model_params_to_chain(chain, params0, is_vega_weighted, is_unit_ttm_vega, verbose, &
                                                   istat) result(fitted)
      type(option_chain_t), intent(in) :: chain
      type(hawkes_jd_params_t), intent(in) :: params0
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, verbose
      integer, intent(out), optional :: istat
      type(hawkes_jd_params_t) :: fitted
      type(hawkes_objective_t), target :: obj
      real(dp) :: x(8), lb(8), ub(8)
      logical :: vw, uv
      integer :: ist
      vw = .true.; uv = .false.
      if (present(is_vega_weighted)) vw = is_vega_weighted
      if (present(is_unit_ttm_vega)) uv = is_unit_ttm_vega
      call set_weights(obj, chain, vw, uv, 1.0_dp)
      obj%p0 = params0
      obj%n_constraints = 1
      x = [params0%sigma, params0%mean_p, params0%mean_m, params0%theta_p, params0%theta_m, &
           0.5_dp*(params0%kappa_p + params0%kappa_m), 0.5_dp*(params0%beta1_p - params0%beta2_p), &
           0.5_dp*(params0%beta2_p - params0%beta2_m)]
      lb = [0.10_dp, 0.01_dp, -0.99_dp, 0.01_dp, 0.01_dp, 1.0_dp, 1.0_dp, 1.0_dp]
      ub = [2.0_dp, 0.99_dp, -0.01_dp, 100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp, 100.0_dp]
      call minimize_slsqp(obj, x, lb, ub, ist, verbose=verbose)
      if (present(istat)) istat = ist
      fitted = unpack_pars(obj, x)
   end function hawkes_calibrate_model_params_to_chain

   !> fit sigma and risk_premia_gamma (scaled by 8 to (-1, 1)) with 1e4 x vega weights,
   !> SLSQP ftol 1e-16 and a forward-difference step of 0.025
   function hawkes_calibrate_risk_premia_gamma_to_chain(chain, params0, is_vega_weighted, is_unit_ttm_vega, maxiter, &
                                                        verbose, istat) result(fitted)
      type(option_chain_t), intent(in) :: chain
      type(hawkes_jd_params_t), intent(in) :: params0
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, verbose
      integer, intent(in), optional :: maxiter
      integer, intent(out), optional :: istat
      type(hawkes_jd_params_t) :: fitted
      type(hawkes_objective_t), target :: obj
      real(dp) :: x(2), lb(2), ub(2)
      logical :: vw, uv
      integer :: ist, mi
      vw = .true.; uv = .false.; mi = 100
      if (present(is_vega_weighted)) vw = is_vega_weighted
      if (present(is_unit_ttm_vega)) uv = is_unit_ttm_vega
      if (present(maxiter)) mi = maxiter
      call set_weights(obj, chain, vw, uv, 10000.0_dp)
      obj%p0 = params0
      obj%gamma_fit = .true.
      obj%fd_step = 0.025_dp
      x = [params0%sigma, params0%risk_premia_gamma/obj%gamma_scaler]
      lb = [0.01_dp, -1.0_dp]
      ub = [1.5_dp, 1.0_dp]
      call minimize_slsqp(obj, x, lb, ub, ist, acc=1e-16_dp, max_iter=mi, verbose=verbose)
      if (present(istat)) istat = ist
      fitted = unpack_pars(obj, x)
   end function hawkes_calibrate_risk_premia_gamma_to_chain

   ! ---------------------------------------------------------------- Monte Carlo

   !> simulate terminal log-returns and both intensities over ttm on 5 x 360 steps per year
   !> (simulate_hawkesjd_terminal); draws follow numpy's legacy global generator
   subroutine simulate_hawkesjd_terminal(ttm, x0, lambda_p0, lambda_m0, params, rng)
      real(dp), intent(in) :: ttm
      real(dp), intent(inout) :: x0(:), lambda_p0(:), lambda_m0(:)
      type(hawkes_jd_params_t), intent(in) :: params
      type(rng_t), intent(inout), optional, target :: rng
      type(rng_t), pointer :: g
      real(dp), allocatable :: w0(:, :), u_p(:, :), u_m(:, :), j_p(:, :), j_m(:, :)
      real(dp), allocatable :: diffusion(:), jump_p(:), jump_m(:)
      real(dp) :: dt, comp_p_dt, comp_m_dt, drift_dt
      integer :: nb_steps, n, t, k
      if (present(rng)) then
         g => rng
      else
         g => global_rng
      end if
      n = size(x0)
      call set_time_grid(ttm, 5*360, nb_steps, dt)
      allocate (w0(n, nb_steps), u_p(n, nb_steps), u_m(n, nb_steps), j_p(n, nb_steps), j_m(n, nb_steps))
      ! numpy fills (nb_steps, nb_path) arrays in C order: path index fastest
      do t = 1, nb_steps
         do k = 1, n
            w0(k, t) = sqrt(dt)*g%normal()
         end do
      end do
      do t = 1, nb_steps
         do k = 1, n
            u_p(k, t) = -log(1e-16_dp + (1.0_dp - 1e-16_dp)*g%uniform())/dt
         end do
      end do
      do t = 1, nb_steps
         do k = 1, n
            u_m(k, t) = -log(1e-16_dp + (1.0_dp - 1e-16_dp)*g%uniform())/dt
         end do
      end do
      do t = 1, nb_steps
         do k = 1, n
            j_p(k, t) = params%shift_p + params%mean_p*(-log(1.0_dp - g%uniform()))
         end do
      end do
      do t = 1, nb_steps
         do k = 1, n
            j_m(k, t) = params%shift_m - (-params%mean_m)*(-log(1.0_dp - g%uniform()))
         end do
      end do
      comp_p_dt = dt*(exp(params%shift_p)/(1.0_dp - params%mean_p) - 1.0_dp)
      comp_m_dt = dt*(exp(params%shift_m)/(1.0_dp - params%mean_m) - 1.0_dp)
      drift_dt = (params%mu - 0.5_dp*params%sigma**2)*dt
      do t = 1, nb_steps
         diffusion = drift_dt - comp_p_dt*lambda_p0 - comp_m_dt*lambda_m0 + params%sigma*w0(:, t)
         jump_p = merge(j_p(:, t), 0.0_dp, lambda_p0 > u_p(:, t))
         jump_m = merge(j_m(:, t), 0.0_dp, lambda_m0 > u_m(:, t))
         x0 = x0 + diffusion + jump_p + jump_m
         lambda_p0 = lambda_p0 + params%kappa_p*(params%theta_p - lambda_p0)*dt + &
                     (params%beta1_p*jump_p + params%beta2_p*jump_m)
         lambda_m0 = lambda_m0 + params%kappa_m*(params%theta_m - lambda_m0)*dt + &
                     (params%beta1_m*jump_p + params%beta2_m*jump_m)
      end do
   end subroutine simulate_hawkesjd_terminal

   !> Monte Carlo chain prices and standard errors (hawkesjd_mc_chain_pricer)
   subroutine hawkesjd_mc_chain_pricer(chain, params, prices, stderrs, nb_path, rng)
      type(option_chain_t), intent(in) :: chain
      type(hawkes_jd_params_t), intent(in) :: params
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      integer, intent(in), optional :: nb_path
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: x0(:), lp(:), lm(:)
      real(dp) :: ttm0
      integer :: n, i, m
      n = 100000
      if (present(nb_path)) n = nb_path
      allocate (x0(n), lp(n), lm(n), prices(size(chain%ttms)), stderrs(size(chain%ttms)))
      x0 = 0.0_dp
      lp = params%lambda_p
      lm = params%lambda_m
      ttm0 = 0.0_dp
      do i = 1, size(chain%ttms)
         call simulate_hawkesjd_terminal(chain%ttms(i) - ttm0, x0, lp, lm, params, rng)
         ttm0 = chain%ttms(i)
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_mc_vars_payoff(x0, x0, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                     chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i))
      end do
   end subroutine hawkesjd_mc_chain_pricer

end module svm_hawkes_jd
