!> Two-state equilibrium regime-switching LogSV. Within regime i the physical volatility is
!>
!>    dsigma = (kappa1_i + kappa2_i sigma)(theta_i - sigma) dt + beta_i sigma dW0 + volvol_i sigma dW1,
!>
!> a growth-to-stress transition carries a negative exponential log jump of the price and a
!> stress-to-growth transition a positive one. A CRRA representative agent with a fixed
!> horizon induces the risk-neutral (money-market) dynamics: Brownian, transition-timing and
!> jump-tail premia follow from a coupled log-polynomial value-coefficient system.
!>
!> Translates models/regime_logsv/{params,equilibrium,simulation}.py and
!> pricers/regime_switch_logsv_pricer.py: the equilibrium solve and its admissibility check,
!> the induced risk-neutral state, the state-conditional log MGFs of the projected option
!> transform (FIRST or SECOND expansion), Fourier chain prices, and the Monte Carlo
!> simulation and chain pricer.
!>
!> Python integrates both systems with scipy's DOP853 (equilibrium rtol 2e-10 with dense
!> output; option transform rtol 2e-7). This port integrates them with the RK45 of svm_ode at
!> tighter tolerances, the option transform separately for each transform point, and
!> evaluates the equilibrium by cubic Hermite interpolation on a 1/2000-year grid, so results
!> agree with Python to within its integration tolerances. Python's Monte Carlo draws from
!> numpy's PCG64 generator; this port uses svm_random, so paths agree statistically.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_regime_logsv
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, linspace
   use svm_option_chain, only: option_chain_t
   use svm_ode, only: ode_system_t, solve_rk45
   use svm_mgf_pricer, only: get_phi_grid, vanilla_slice_pricer_with_mgf_grid
   use svm_mc_payoffs, only: compute_mc_vars_payoff
   use svm_random, only: rng_t
   use svm_logsv_affine, only: EXPANSION_FIRST, EXPANSION_SECOND
   implicit none
   private

   public :: EXPANSION_FIRST, EXPANSION_SECOND

   integer, parameter, public :: REGIME_GROWTH = 1, REGIME_STRESS = 2
   integer, parameter, public :: CLOSURE_LOG_LINEAR = 1, CLOSURE_LOG_QUADRATIC = 2

   !> RegimeLogSvDynamics: physical LogSV coefficients within one regime
   type, public :: regime_dynamics_t
      real(dp) :: theta = 0.2_dp, kappa1 = 1.0_dp, kappa2 = 1.0_dp, beta = 0.0_dp, volvol = 1.0_dp
   contains
      procedure :: vartheta2 => rd_vartheta2
      procedure :: kappa_bar => rd_kappa_bar
   end type regime_dynamics_t

   !> RegimeTransition: physical intensity and signed exponential log-jump mean
   type, public :: regime_transition_t
      real(dp) :: intensity = 0.0_dp, mean_log_jump = 0.0_dp
   end type regime_transition_t

   !> CrraRiskPremia: utility power u < 1, agent horizon, closure degree
   type, public :: crra_risk_premia_t
      real(dp) :: utility_power = 0.0_dp, agent_horizon = 1.0_dp
      integer :: closure = CLOSURE_LOG_LINEAR
   end type crra_risk_premia_t

   !> RegimeRiskPremiaScales: diagnostic multipliers (all one at equilibrium)
   type, public :: risk_premia_scales_t
      real(dp) :: equity_brownian = 1.0_dp, orthogonal_brownian = 1.0_dp, timing = 1.0_dp, tail = 1.0_dp
   end type risk_premia_scales_t

   !> RegimeSwitchLogSvParams: regimes and transitions ordered growth, stress;
   !> build with new_regime_switch_params, which validates them
   type, public :: regime_switch_params_t
      real(dp) :: sigma0 = 0.2_dp
      type(regime_dynamics_t) :: regimes(2)
      type(regime_transition_t) :: transitions(2)
      type(crra_risk_premia_t) :: risk_premia
      integer :: initial_regime = REGIME_GROWTH
   contains
      procedure :: jump_mgf => rp_jump_mgf
      procedure :: validate_jump_moment => rp_validate_jump_moment
      procedure :: transition_factor => rp_transition_factor
      procedure :: relative_risk_aversion => rp_rra
   end type regime_switch_params_t

   !> EquilibriumSolution: coefficients on a uniform horizon grid with derivatives
   type, public :: equilibrium_solution_t
      type(regime_switch_params_t) :: params
      integer :: degree = 1
      real(dp) :: h = 0.0_dp
      real(dp), allocatable :: values(:, :, :), slopes(:, :, :)   !< (0:degree, 2, 0:n)
   contains
      procedure :: coefficients => eq_coefficients
      procedure :: log_value_coefficient => eq_log_value
      procedure :: volatility_loading => eq_loading
      procedure :: log_timing_ratio => eq_timing
   end type equilibrium_solution_t

   !> RiskNeutralState at one horizon for a vector of volatilities
   type, public :: risk_neutral_state_t
      real(dp), allocatable :: volatility_drift(:), transition_intensity(:), volatility_loading(:), log_timing_ratio(:)
      real(dp) :: mean_log_jump = 0.0_dp, arithmetic_jump_mean = 0.0_dp
   end type risk_neutral_state_t

   !> growth- and stress-conditioned prices and Black vols
   type, public :: state_conditional_chain_t
      type(vec_t), allocatable :: growth_prices(:), growth_implied_vols(:), stress_prices(:), stress_implied_vols(:)
   end type state_conditional_chain_t

   !> terminal sample of the induced-Q simulation
   type, public :: regime_terminal_sample_t
      real(dp), allocatable :: log_forward_return(:), sigma(:), qvar(:)
      integer, allocatable :: regime(:)
   end type regime_terminal_sample_t

   type, extends(ode_system_t) :: equilibrium_system_t
      type(regime_switch_params_t) :: p
      integer :: degree = 1
   contains
      procedure :: rhs => equilibrium_rhs
   end type equilibrium_system_t

   type, extends(ode_system_t) :: option_system_t
      type(regime_switch_params_t) :: p
      type(equilibrium_solution_t), pointer :: eq => null()
      type(risk_premia_scales_t) :: scales
      real(dp) :: ttm = 0.0_dp
      complex(dp) :: phi = (0.0_dp, 0.0_dp)
      integer :: degree = 4
   contains
      procedure :: rhs => option_rhs
   end type option_system_t

   real(dp), parameter :: EQ_STEPS_PER_YEAR = 2000.0_dp

   public :: new_regime_switch_params, solve_regime_switch_equilibrium, evaluate_risk_neutral_state
   public :: compute_regime_switch_log_mgf_grid, regime_switch_logsv_chain_pricer, regime_switch_price_chain
   public :: regime_switch_state_conditional_prices_with_vols, simulate_regime_switch_logsv_terminal
   public :: regime_switch_logsv_mc_chain_pricer, regime_switch_set_vol_scaler

contains

   ! ---------------------------------------------------------------- parameters

   pure real(dp) function rd_vartheta2(self)
      class(regime_dynamics_t), intent(in) :: self
      rd_vartheta2 = self%beta*self%beta + self%volvol*self%volvol
   end function rd_vartheta2

   pure real(dp) function rd_kappa_bar(self)
      class(regime_dynamics_t), intent(in) :: self
      rd_kappa_bar = self%kappa1 + self%kappa2*self%theta
   end function rd_kappa_bar

   pure real(dp) function rp_rra(self)
      class(regime_switch_params_t), intent(in) :: self
      rp_rra = 1.0_dp - self%risk_premia%utility_power
   end function rp_rra

   !> physical jump MGF E[exp(z J)] = 1 / (1 - mean z) in source regime r
   elemental complex(dp) function rp_jump_mgf(self, regime, z) result(m)
      class(regime_switch_params_t), intent(in) :: self
      integer, intent(in) :: regime
      complex(dp), intent(in) :: z
      m = 1.0_dp/(1.0_dp - self%transitions(regime)%mean_log_jump*z)
   end function rp_jump_mgf

   !> stop when an exponential jump moment of real part re(z) does not exist
   subroutine rp_validate_jump_moment(self, regime, z)
      class(regime_switch_params_t), intent(in) :: self
      integer, intent(in) :: regime
      complex(dp), intent(in) :: z(:)
      real(dp) :: mean
      mean = self%transitions(regime)%mean_log_jump
      if (mean == 0.0_dp) return
      if (any(1.0_dp - mean*real(z, dp) <= 0.0_dp)) error stop 'regime switch: requested jump moment does not exist'
   end subroutine rp_validate_jump_moment

   !> CRRA equilibrium transition factor Lambda_i
   real(dp) function rp_transition_factor(self, regime) result(v)
      class(regime_switch_params_t), intent(in) :: self
      integer, intent(in) :: regime
      real(dp) :: u
      u = self%risk_premia%utility_power
      v = real((1.0_dp - u)*self%jump_mgf(regime, cmplx(u, 0.0_dp, dp)) + &
               u*self%jump_mgf(regime, cmplx(u - 1.0_dp, 0.0_dp, dp)), dp)
   end function rp_transition_factor

   !> validated parameter set (RegimeSwitchLogSvParams.__post_init__)
   function new_regime_switch_params(sigma0, regimes, transitions, risk_premia, initial_regime) result(p)
      real(dp), intent(in) :: sigma0
      type(regime_dynamics_t), intent(in) :: regimes(2)
      type(regime_transition_t), intent(in) :: transitions(2)
      type(crra_risk_premia_t), intent(in) :: risk_premia
      integer, intent(in), optional :: initial_regime
      type(regime_switch_params_t) :: p
      integer :: r
      real(dp) :: u, factor
      if (.not. is_finite(sigma0) .or. sigma0 <= 0.0_dp) error stop 'sigma0 must be finite and positive'
      do r = 1, 2
         associate (d => regimes(r))
            if (.not. (is_finite(d%theta) .and. is_finite(d%kappa1) .and. is_finite(d%kappa2) .and. &
                       is_finite(d%beta) .and. is_finite(d%volvol))) error stop 'regime LogSV parameters must be finite'
            if (d%theta <= 0.0_dp) error stop 'theta must be positive'
            if (d%kappa1 <= 0.0_dp) error stop 'kappa1 must be positive'
            if (d%kappa2 < 0.0_dp) error stop 'kappa2 must be non-negative'
            if (d%volvol < 0.0_dp) error stop 'volvol must be non-negative'
         end associate
         if (.not. is_finite(transitions(r)%intensity) .or. transitions(r)%intensity < 0.0_dp) &
            error stop 'transition intensity must be finite and non-negative'
         if (.not. is_finite(transitions(r)%mean_log_jump)) error stop 'mean_log_jump must be finite'
         if (transitions(r)%mean_log_jump >= 0.5_dp) &
            error stop 'positive mean_log_jump must be below 0.5 so Monte Carlo payoffs have finite variance'
      end do
      if (.not. is_finite(risk_premia%utility_power) .or. risk_premia%utility_power >= 1.0_dp) &
         error stop 'CRRA utility_power must be finite and below one'
      if (.not. is_finite(risk_premia%agent_horizon) .or. risk_premia%agent_horizon <= 0.0_dp) &
         error stop 'agent_horizon must be finite and positive'
      if (risk_premia%closure /= CLOSURE_LOG_LINEAR .and. risk_premia%closure /= CLOSURE_LOG_QUADRATIC) &
         error stop 'closure must be CLOSURE_LOG_LINEAR or CLOSURE_LOG_QUADRATIC'
      if (transitions(REGIME_GROWTH)%mean_log_jump > 0.0_dp) &
         error stop 'the growth-to-stress transition must be a crash or zero jump'
      if (transitions(REGIME_STRESS)%mean_log_jump < 0.0_dp) &
         error stop 'the stress-to-growth transition must be a recovery or zero jump'
      p%sigma0 = sigma0
      p%regimes = regimes
      p%transitions = transitions
      p%risk_premia = risk_premia
      if (present(initial_regime)) p%initial_regime = initial_regime
      if (p%initial_regime /= REGIME_GROWTH .and. p%initial_regime /= REGIME_STRESS) &
         error stop 'initial_regime must be REGIME_GROWTH or REGIME_STRESS'
      u = risk_premia%utility_power
      do r = 1, 2
         call p%validate_jump_moment(r, [cmplx(u, 0.0_dp, dp), cmplx(u - 1.0_dp, 0.0_dp, dp)])
         factor = p%transition_factor(r)
         if (.not. is_finite(factor) .or. factor <= 0.0_dp) &
            error stop 'equilibrium transition factor must be positive'
      end do
   end function new_regime_switch_params

   ! ---------------------------------------------------------------- polynomials (ascending, 0:deg)

   pure function pad(a, deg) result(o)
      complex(dp), intent(in) :: a(0:)
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      integer :: n
      o = (0.0_dp, 0.0_dp)
      n = min(size(a) - 1, deg)
      o(0:n) = a(0:n)
   end function pad

   pure function pmul(a, b, deg) result(o)
      complex(dp), intent(in) :: a(0:deg), b(0:deg)
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      integer :: t, i
      o = (0.0_dp, 0.0_dp)
      do t = 0, deg
         do i = 0, t
            o(t) = o(t) + a(i)*b(t - i)
         end do
      end do
   end function pmul

   pure function pder(a, deg) result(o)
      complex(dp), intent(in) :: a(0:deg)
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      integer :: i
      o = (0.0_dp, 0.0_dp)
      do i = 1, deg
         o(i - 1) = i*a(i)
      end do
   end function pder

   !> coefficients of P(v + delta)
   pure function pshift(a, delta, deg) result(o)
      complex(dp), intent(in) :: a(0:deg)
      real(dp), intent(in) :: delta
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      integer :: k, j
      o = (0.0_dp, 0.0_dp)
      do k = 0, deg
         do j = k, deg
            o(k) = o(k) + binom(j, k)*a(j)*delta**(j - k)
         end do
      end do
   end function pshift

   pure real(dp) function binom(n, k)
      integer, intent(in) :: n, k
      integer :: i
      binom = 1.0_dp
      do i = 1, k
         binom = binom*real(n - k + i, dp)/real(i, dp)
      end do
      binom = anint(binom)
   end function binom

   !> Taylor coefficients of exp(P(v))
   pure function pexp(a, deg) result(o)
      complex(dp), intent(in) :: a(0:deg)
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      integer :: k, i
      o = (0.0_dp, 0.0_dp)
      o(0) = exp(a(0))
      do k = 1, deg
         do i = 1, k
            o(k) = o(k) + i*a(i)*o(k - i)/real(k, dp)
         end do
      end do
   end function pexp

   pure complex(dp) function pval(a, x) result(v)
      complex(dp), intent(in) :: a(0:)
      real(dp), intent(in) :: x
      integer :: i
      v = (0.0_dp, 0.0_dp)
      do i = size(a) - 1, 0, -1
         v = v*x + a(i)
      end do
   end function pval

   pure function sigma2_poly(theta, deg) result(o)
      real(dp), intent(in) :: theta
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      o = (0.0_dp, 0.0_dp)
      o(0) = theta*theta
      if (deg >= 1) o(1) = 2.0_dp*theta
      if (deg >= 2) o(2) = 1.0_dp
   end function sigma2_poly

   pure function physical_drift_poly(d, deg) result(o)
      type(regime_dynamics_t), intent(in) :: d
      integer, intent(in) :: deg
      complex(dp) :: o(0:deg)
      o = (0.0_dp, 0.0_dp)
      if (deg >= 1) o(1) = -d%kappa_bar()
      if (deg >= 2) o(2) = -d%kappa2
   end function physical_drift_poly

   !> target-minus-source polynomial at the same physical volatility; c(0:deg, 2)
   pure function regime_difference(c, p, regime, deg) result(o)
      complex(dp), intent(in) :: c(0:, :)
      type(regime_switch_params_t), intent(in) :: p
      integer, intent(in) :: regime, deg
      complex(dp) :: o(0:deg)
      integer :: other
      other = 3 - regime
      o = pshift(pad(c(:, other), deg), p%regimes(regime)%theta - p%regimes(other)%theta, deg) - pad(c(:, regime), deg)
   end function regime_difference

   ! ---------------------------------------------------------------- equilibrium

   subroutine equilibrium_rhs(self, t, y, dydt)
      class(equilibrium_system_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      complex(dp) :: c(0:self%degree, 2), first(0:self%degree), second(0:self%degree), s2(0:self%degree)
      complex(dp) :: local(0:self%degree), coupling(0:self%degree)
      real(dp) :: u, qvar_loading
      integer :: r, d
      d = self%degree
      c = reshape(y, [d + 1, 2])
      u = self%p%risk_premia%utility_power
      qvar_loading = 0.5_dp*u*(1.0_dp - u)
      do r = 1, 2
         associate (dyn => self%p%regimes(r))
            first = pder(c(:, r), d)
            second = pder(first, d)
            s2 = sigma2_poly(dyn%theta, d)
            local = pmul(physical_drift_poly(dyn, d), first, d)
            local = local + 0.5_dp*dyn%vartheta2()*pmul(s2, second + pmul(first, first, d), d)
            local = local + qvar_loading*s2
         end associate
         coupling = self%p%transitions(r)%intensity*self%p%transition_factor(r)*pexp(regime_difference(c, self%p, r, d), d)
         coupling(0) = coupling(0) - self%p%transitions(r)%intensity
         dydt(r*(d + 1) - d:r*(d + 1)) = local + coupling
      end do
   end subroutine equilibrium_rhs

   !> solve the CRRA coefficient system on [0, agent_horizon] (time to agent horizon) and
   !> check continuous-boundary admissibility (solve_regime_switch_equilibrium)
   function solve_regime_switch_equilibrium(params) result(sol)
      type(regime_switch_params_t), intent(in) :: params
      type(equilibrium_solution_t) :: sol
      type(equilibrium_system_t) :: sys
      complex(dp), allocatable :: y(:), f(:)
      real(dp) :: hmax
      integer :: n, k, d
      logical :: ok
      d = params%risk_premia%closure
      hmax = params%risk_premia%agent_horizon
      n = max(8, ceiling(hmax*EQ_STEPS_PER_YEAR))
      sol%params = params
      sol%degree = d
      sol%h = hmax/real(n, dp)
      sys%p = params
      sys%degree = d
      allocate (sol%values(0:d, 2, 0:n), sol%slopes(0:d, 2, 0:n), y(2*(d + 1)), f(2*(d + 1)))
      y = (0.0_dp, 0.0_dp)
      do k = 0, n
         if (k > 0) then
            call solve_rk45(sys, (k - 1)*sol%h, k*sol%h, y, ok, rtol=1e-12_dp, atol=1e-14_dp)
            if (.not. ok) error stop 'equilibrium ODE failed'
         end if
         call sys%rhs(k*sol%h, y, f)
         sol%values(:, :, k) = reshape(real(y, dp), [d + 1, 2])
         sol%slopes(:, :, k) = reshape(real(f, dp), [d + 1, 2])
      end do
      if (.not. all(is_finite(sol%values))) error stop 'non-finite equilibrium coefficients'
      call validate_admissibility(sol)
   end function solve_regime_switch_equilibrium

   !> both regimes' coefficients (0:degree, 2) at a remaining agent horizon (cubic Hermite)
   function eq_coefficients(self, horizon) result(c)
      class(equilibrium_solution_t), intent(in) :: self
      real(dp), intent(in) :: horizon
      real(dp) :: c(0:self%degree, 2)
      real(dp) :: hz, s, h00, h10, h01, h11, hmax
      integer :: k, n
      hmax = self%params%risk_premia%agent_horizon
      if (horizon < -1.0e-12_dp .or. horizon > hmax + 1.0e-12_dp) &
         error stop 'horizon is outside the solved representative-agent interval'
      hz = min(max(horizon, 0.0_dp), hmax)
      n = size(self%values, 3) - 1
      k = min(int(hz/self%h), n - 1)
      s = (hz - k*self%h)/self%h
      h00 = (1.0_dp + 2.0_dp*s)*(1.0_dp - s)**2
      h10 = s*(1.0_dp - s)**2
      h01 = s*s*(3.0_dp - 2.0_dp*s)
      h11 = s*s*(s - 1.0_dp)
      c = h00*self%values(:, :, k) + h10*self%h*self%slopes(:, :, k) + h01*self%values(:, :, k + 1) + &
          h11*self%h*self%slopes(:, :, k + 1)
   end function eq_coefficients

   real(dp) function eq_log_value(self, horizon, sigma, regime) result(v)
      class(equilibrium_solution_t), intent(in) :: self
      real(dp), intent(in) :: horizon, sigma
      integer, intent(in) :: regime
      real(dp) :: c(0:self%degree, 2)
      c = self%coefficients(horizon)
      v = real(pval(cmplx(c(:, regime), 0.0_dp, dp), sigma - self%params%regimes(regime)%theta), dp)
   end function eq_log_value

   !> d log(g_i) / d sigma
   real(dp) function eq_loading(self, horizon, sigma, regime) result(v)
      class(equilibrium_solution_t), intent(in) :: self
      real(dp), intent(in) :: horizon, sigma
      integer, intent(in) :: regime
      real(dp) :: c(0:self%degree, 2)
      c = self%coefficients(horizon)
      v = real(pval(pder(cmplx(c(:, regime), 0.0_dp, dp), self%degree), sigma - self%params%regimes(regime)%theta), dp)
   end function eq_loading

   !> log(g_j / g_i) at the same physical volatility
   real(dp) function eq_timing(self, horizon, sigma, regime) result(v)
      class(equilibrium_solution_t), intent(in) :: self
      real(dp), intent(in) :: horizon, sigma
      integer, intent(in) :: regime
      real(dp) :: c(0:self%degree, 2)
      integer :: other
      other = 3 - regime
      c = self%coefficients(horizon)
      v = real(pval(cmplx(c(:, other), 0.0_dp, dp), sigma - self%params%regimes(other)%theta) - &
               pval(cmplx(c(:, regime), 0.0_dp, dp), sigma - self%params%regimes(regime)%theta), dp)
   end function eq_timing

   !> reject an outward cubic Q drift or a failed continuous share-measure diagnostic
   subroutine validate_admissibility(sol)
      type(equilibrium_solution_t), intent(in) :: sol
      real(dp), parameter :: tolerance = 1.0e-10_dp
      real(dp), allocatable :: horizons(:)
      real(dp) :: c(0:sol%degree, 2), linear, quadratic, cubic, effective, required, hmax
      integer :: k, r, count
      hmax = sol%params%risk_premia%agent_horizon
      count = max(33, ceiling(24.0_dp*hmax) + 1)
      horizons = linspace(0.0_dp, hmax, count)
      do k = 1, count
         c = sol%coefficients(horizons(k))
         do r = 1, 2
            associate (d => sol%params%regimes(r))
               linear = c(1, r)
               quadratic = 0.0_dp
               if (sol%degree == 2) quadratic = c(2, r)
               cubic = 2.0_dp*d%vartheta2()*quadratic
               if (cubic > tolerance) error stop 'LOG_QUADRATIC induces an outward cubic Q-volatility drift'
               effective = d%kappa2 + d%beta*sol%params%relative_risk_aversion() - d%vartheta2()*linear + &
                           2.0_dp*d%vartheta2()*quadratic*d%theta
               required = max(0.0_dp, d%beta)
               if (effective + tolerance < required) &
                  error stop 'induced Q dynamics fail the continuous-boundary admissibility diagnostic'
            end associate
         end do
      end do
   end subroutine validate_admissibility

   !> induced risk-neutral state at one horizon for volatilities sigma in one regime
   function evaluate_risk_neutral_state(params, eq, horizon, sigma, regime, scales) result(st)
      type(regime_switch_params_t), intent(in) :: params
      type(equilibrium_solution_t), intent(in) :: eq
      real(dp), intent(in) :: horizon, sigma(:)
      integer, intent(in) :: regime
      type(risk_premia_scales_t), intent(in), optional :: scales
      type(risk_neutral_state_t) :: st
      type(risk_premia_scales_t) :: sc
      real(dp) :: c(0:eq%degree, 2), tail_tilt, timing_scale, ell_tilt, physical_mean, loading_scale
      complex(dp) :: first(0:eq%degree)
      integer :: k, other, n
      logical :: full
      if (present(scales)) sc = scales
      full = sc%equity_brownian == 1.0_dp .and. sc%orthogonal_brownian == 1.0_dp .and. sc%timing == 1.0_dp .and. &
             sc%tail == 1.0_dp
      if (any(.not. is_finite(sigma)) .or. any(sigma <= 0.0_dp)) error stop 'sigma must be finite and positive'
      n = size(sigma)
      other = 3 - regime
      c = eq%coefficients(horizon)
      first = pder(cmplx(c(:, regime), 0.0_dp, dp), eq%degree)
      allocate (st%volatility_loading(n), st%log_timing_ratio(n), st%volatility_drift(n), st%transition_intensity(n))
      do k = 1, n
         st%volatility_loading(k) = real(pval(first, sigma(k) - params%regimes(regime)%theta), dp)
         st%log_timing_ratio(k) = real(pval(cmplx(c(:, other), 0.0_dp, dp), sigma(k) - params%regimes(other)%theta) - &
                                       pval(cmplx(c(:, regime), 0.0_dp, dp), sigma(k) - params%regimes(regime)%theta), dp)
      end do
      associate (d => params%regimes(regime))
         st%volatility_drift = (d%kappa1 + d%kappa2*sigma)*(d%theta - sigma)
         if (full) then
            st%volatility_drift = st%volatility_drift - d%beta*params%relative_risk_aversion()*sigma**2
            st%volatility_drift = st%volatility_drift + d%vartheta2()*st%volatility_loading*sigma**2
            tail_tilt = params%risk_premia%utility_power - 1.0_dp
            timing_scale = 1.0_dp
         else
            st%volatility_drift = st%volatility_drift - sc%equity_brownian*d%beta*params%relative_risk_aversion()*sigma**2
            loading_scale = sc%equity_brownian*d%beta**2 + sc%orthogonal_brownian*d%volvol**2
            st%volatility_drift = st%volatility_drift + loading_scale*st%volatility_loading*sigma**2
            tail_tilt = sc%tail*(params%risk_premia%utility_power - 1.0_dp)
            timing_scale = sc%timing
         end if
      end associate
      call params%validate_jump_moment(regime, [cmplx(tail_tilt, 0.0_dp, dp), cmplx(tail_tilt + 1.0_dp, 0.0_dp, dp)])
      ell_tilt = real(params%jump_mgf(regime, cmplx(tail_tilt, 0.0_dp, dp)), dp)
      physical_mean = params%transitions(regime)%mean_log_jump
      st%mean_log_jump = physical_mean/(1.0_dp - physical_mean*tail_tilt)
      st%arithmetic_jump_mean = real(params%jump_mgf(regime, cmplx(tail_tilt + 1.0_dp, 0.0_dp, dp)), dp)/ell_tilt - 1.0_dp
      st%transition_intensity = params%transitions(regime)%intensity*exp(timing_scale*st%log_timing_ratio)*ell_tilt
      if (.not. all(is_finite(st%volatility_drift)) .or. .not. all(is_finite(st%transition_intensity))) &
         error stop 'non-finite induced risk-neutral state'
      if (any(st%transition_intensity < 0.0_dp)) error stop 'negative induced transition intensity'
   end function evaluate_risk_neutral_state

   ! ---------------------------------------------------------------- option transform

   subroutine option_rhs(self, t, y, dydt)
      class(option_system_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      integer :: d, r
      complex(dp) :: c(0:self%degree, 2), eqc(0:self%degree, 2), first(0:self%degree), second(0:self%degree)
      complex(dp) :: s2(0:self%degree), local(0:self%degree), drift(0:self%degree), loading(0:self%degree)
      complex(dp) :: timing_ratio(0:self%degree), price_ratio(0:self%degree), bracket(0:self%degree)
      complex(dp) :: ell_tilt, ell_shifted, comp_diff, phi
      real(dp) :: tail_tilt, loading_scale, ec(0:self%eq%degree, 2)
      logical :: full
      d = self%degree
      phi = self%phi
      c = reshape(y, [d + 1, 2])
      ec = self%eq%coefficients(self%p%risk_premia%agent_horizon - self%ttm + t)
      eqc = (0.0_dp, 0.0_dp)
      eqc(0:self%eq%degree, :) = cmplx(ec, 0.0_dp, dp)
      full = self%scales%equity_brownian == 1.0_dp .and. self%scales%orthogonal_brownian == 1.0_dp .and. &
             self%scales%timing == 1.0_dp .and. self%scales%tail == 1.0_dp
      if (full) then
         tail_tilt = self%p%risk_premia%utility_power - 1.0_dp
      else
         tail_tilt = self%scales%tail*(self%p%risk_premia%utility_power - 1.0_dp)
      end if
      do r = 1, 2
         associate (dyn => self%p%regimes(r))
            s2 = sigma2_poly(dyn%theta, d)
            first = pder(c(:, r), d)
            second = pder(first, d)
            ! _risk_neutral_drift_polynomial
            loading = pder(eqc(:, r), d)
            drift = physical_drift_poly(dyn, d)
            if (full) then
               drift = drift - dyn%beta*self%p%relative_risk_aversion()*s2
               drift = drift + dyn%vartheta2()*pmul(s2, loading, d)
            else
               drift = drift - self%scales%equity_brownian*dyn%beta*self%p%relative_risk_aversion()*s2
               loading_scale = self%scales%equity_brownian*dyn%beta**2 + self%scales%orthogonal_brownian*dyn%volvol**2
               drift = drift + loading_scale*pmul(s2, loading, d)
            end if
            local = pmul(drift, first, d)
            local = local + 0.5_dp*dyn%vartheta2()*pmul(s2, second + pmul(first, first, d), d)
            local = local - dyn%beta*phi*pmul(s2, first, d)
            local = local + 0.5_dp*phi*(phi + 1.0_dp)*s2
         end associate
         if (full) then
            timing_ratio = pexp(regime_difference(eqc, self%p, r, d), d)
         else
            timing_ratio = pexp(self%scales%timing*regime_difference(eqc, self%p, r, d), d)
         end if
         price_ratio = pexp(regime_difference(c, self%p, r, d), d)
         ell_tilt = self%p%jump_mgf(r, cmplx(tail_tilt, 0.0_dp, dp))
         ell_shifted = self%p%jump_mgf(r, tail_tilt - phi)
         comp_diff = self%p%jump_mgf(r, cmplx(tail_tilt + 1.0_dp, 0.0_dp, dp)) - ell_tilt
         bracket = ell_shifted*price_ratio
         bracket(0) = bracket(0) + phi*comp_diff - ell_tilt
         dydt(r*(d + 1) - d:r*(d + 1)) = local + self%p%transitions(r)%intensity*pmul(timing_ratio, bracket, d)
      end do
   end subroutine option_rhs

   integer function option_degree(expansion_order)
      integer, intent(in) :: expansion_order
      select case (expansion_order)
      case (EXPANSION_FIRST)
         option_degree = 2
      case (EXPANSION_SECOND)
         option_degree = 4
      case default
         error stop 'regime-switching options support FIRST or SECOND expansion'
      end select
   end function option_degree

   !> log E^Q[exp(-phi X_T) | regime_0 = i] for both initial regimes: (2, size(phi_grid))
   function compute_regime_switch_log_mgf_grid(params, ttm, phi_grid, eq, scales, expansion_order) result(log_mgf)
      type(regime_switch_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      complex(dp), intent(in) :: phi_grid(:)
      type(equilibrium_solution_t), intent(in), target :: eq
      type(risk_premia_scales_t), intent(in), optional :: scales
      integer, intent(in), optional :: expansion_order
      complex(dp) :: log_mgf(2, size(phi_grid))
      type(option_system_t) :: sys
      complex(dp), allocatable :: y(:)
      real(dp) :: tail_tilt, max_step, t0, t1
      integer :: d, k, r, eo
      logical :: ok
      if (.not. is_finite(ttm) .or. ttm <= 0.0_dp .or. ttm > params%risk_premia%agent_horizon) &
         error stop 'ttm must lie in (0, agent_horizon]'
      if (.not. all(is_finite(real(phi_grid, dp))) .or. .not. all(is_finite(aimag(phi_grid)))) &
         error stop 'phi_grid must be finite'
      eo = EXPANSION_SECOND
      if (present(expansion_order)) eo = expansion_order
      d = option_degree(eo)
      if (present(scales)) sys%scales = scales
      tail_tilt = sys%scales%tail*(params%risk_premia%utility_power - 1.0_dp)
      do r = 1, 2
         call params%validate_jump_moment(r, [cmplx(tail_tilt, 0.0_dp, dp), cmplx(tail_tilt + 1.0_dp, 0.0_dp, dp)])
         call params%validate_jump_moment(r, tail_tilt - phi_grid)
      end do
      sys%p = params
      sys%eq => eq
      sys%ttm = ttm
      sys%degree = d
      max_step = min(1.0_dp/24.0_dp, ttm/4.0_dp)
      allocate (y(2*(d + 1)))
      do k = 1, size(phi_grid)
         sys%phi = phi_grid(k)
         y = (0.0_dp, 0.0_dp)
         t0 = 0.0_dp
         do while (t0 < ttm)
            t1 = min(ttm, t0 + max_step)
            if (ttm - t1 < 1e-12_dp*ttm) t1 = ttm
            call solve_rk45(sys, t0, t1, y, ok, rtol=1e-11_dp, atol=1e-13_dp)
            if (.not. ok) error stop 'option MGF ODE failed'
            t0 = t1
         end do
         if (.not. all(is_finite(real(y, dp))) .or. .not. all(is_finite(aimag(y)))) &
            error stop 'non-finite option-transform coefficients'
         do r = 1, 2
            log_mgf(r, k) = pval(y(r*(d + 1) - d:r*(d + 1)), params%sigma0 - params%regimes(r)%theta)
         end do
      end do
   end function compute_regime_switch_log_mgf_grid

   pure real(dp) function regime_switch_set_vol_scaler(sigma0, shortest_ttm) result(s)
      real(dp), intent(in) :: sigma0, shortest_ttm
      s = sigma0*sqrt(min(shortest_ttm, 0.5_dp/12.0_dp))
   end function regime_switch_set_vol_scaler

   subroutine validate_chain(params, chain)
      type(regime_switch_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      integer :: i
      if (chain%ttms(size(chain%ttms)) > params%risk_premia%agent_horizon) &
         error stop 'every option maturity must be no greater than agent_horizon'
      do i = 1, size(chain%ttms)
         if (any(chain%optiontypes_ttms(i)%v /= 'C' .and. chain%optiontypes_ttms(i)%v /= 'P')) &
            error stop 'only ordinary European C/P payoffs are supported'
      end do
   end subroutine validate_chain

   !> growth- and stress-conditioned chain prices from one equilibrium (regime_switch_logsv_chain_pricer)
   subroutine regime_switch_logsv_chain_pricer(params, chain, growth_prices, stress_prices, eq, scales, &
                                               expansion_order, max_phi, vol_scaler)
      type(regime_switch_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      type(vec_t), allocatable, intent(out) :: growth_prices(:), stress_prices(:)
      type(equilibrium_solution_t), intent(in), optional, target :: eq
      type(risk_premia_scales_t), intent(in), optional :: scales
      integer, intent(in), optional :: expansion_order, max_phi
      real(dp), intent(in), optional :: vol_scaler
      type(equilibrium_solution_t), target :: own
      type(equilibrium_solution_t), pointer :: e
      complex(dp), allocatable :: phi_grid(:), log_mgf(:, :)
      real(dp) :: vs
      integer :: n_phi, i
      call validate_chain(params, chain)
      n_phi = 1601
      if (present(max_phi)) n_phi = max_phi
      if (n_phi < 3 .or. mod(n_phi, 2) == 0) error stop 'max_phi must be an odd integer of at least three'
      if (present(vol_scaler)) then
         vs = vol_scaler
      else
         vs = regime_switch_set_vol_scaler(params%sigma0, chain%ttms(1))
      end if
      if (.not. is_finite(vs) .or. vs <= 0.0_dp) error stop 'vol_scaler must be finite and positive'
      if (present(eq)) then
         e => eq
      else
         own = solve_regime_switch_equilibrium(params)
         e => own
      end if
      phi_grid = get_phi_grid(.true., n_phi, vs)
      allocate (growth_prices(size(chain%ttms)), stress_prices(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         log_mgf = compute_regime_switch_log_mgf_grid(params, chain%ttms(i), phi_grid, e, scales, expansion_order)
         allocate (growth_prices(i)%v(size(chain%strikes_ttms(i)%v)), stress_prices(i)%v(size(chain%strikes_ttms(i)%v)))
         growth_prices(i)%v = vanilla_slice_pricer_with_mgf_grid(log_mgf(REGIME_GROWTH, :), phi_grid, chain%forwards(i), &
                                                                 chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                                                 chain%discfactors(i), .true.)
         stress_prices(i)%v = vanilla_slice_pricer_with_mgf_grid(log_mgf(REGIME_STRESS, :), phi_grid, chain%forwards(i), &
                                                                 chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                                                 chain%discfactors(i), .true.)
      end do
   end subroutine regime_switch_logsv_chain_pricer

   !> RegimeSwitchLogSVPricer.price_chain: prices conditional on the selected initial regime
   function regime_switch_price_chain(chain, params, initial_regime, expansion_order) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(regime_switch_params_t), intent(in) :: params
      integer, intent(in), optional :: initial_regime, expansion_order
      type(vec_t), allocatable :: prices(:)
      type(vec_t), allocatable :: g(:), s(:)
      integer :: r
      r = params%initial_regime
      if (present(initial_regime)) r = initial_regime
      call regime_switch_logsv_chain_pricer(params, chain, g, s, expansion_order=expansion_order)
      if (r == REGIME_GROWTH) then
         prices = g
      else
         prices = s
      end if
   end function regime_switch_price_chain

   !> prices and Black vols conditional on growth and on stress
   function regime_switch_state_conditional_prices_with_vols(chain, params, expansion_order) result(res)
      type(option_chain_t), intent(in) :: chain
      type(regime_switch_params_t), intent(in) :: params
      integer, intent(in), optional :: expansion_order
      type(state_conditional_chain_t) :: res
      call regime_switch_logsv_chain_pricer(params, chain, res%growth_prices, res%stress_prices, &
                                            expansion_order=expansion_order)
      res%growth_implied_vols = chain%compute_model_ivols_from_chain_data(res%growth_prices)
      res%stress_implied_vols = chain%compute_model_ivols_from_chain_data(res%stress_prices)
   end function regime_switch_state_conditional_prices_with_vols

   ! ---------------------------------------------------------------- Monte Carlo

   !> exp(-|mean|-scaled) exponential draw with sign of mean
   subroutine simulate_interval(params, eq, log_return, sigma, qvar, regimes, time0, interval, steps_per_year, rng)
      type(regime_switch_params_t), intent(in) :: params
      type(equilibrium_solution_t), intent(in) :: eq
      real(dp), intent(inout) :: log_return(:), sigma(:), qvar(:)
      integer, intent(inout) :: regimes(:)
      real(dp), intent(in) :: time0, interval
      integer, intent(in) :: steps_per_year
      type(rng_t), intent(inout) :: rng
      type(risk_neutral_state_t) :: st
      real(dp), allocatable :: log_sigma(:), normal0(:), normal1(:), old_sigma(:)
      integer, allocatable :: source(:), idx(:)
      real(dp) :: dt, sqrt_dt, horizon, prob, mean
      integer :: steps, step, n, k, r, j
      if (interval <= 0.0_dp) error stop 'simulation interval must be positive'
      steps = max(1, ceiling(interval*steps_per_year))
      dt = interval/steps
      sqrt_dt = sqrt(dt)
      n = size(sigma)
      log_sigma = log(sigma)
      allocate (normal0(n), normal1(n))
      do step = 0, steps - 1
         horizon = params%risk_premia%agent_horizon - (time0 + step*dt)
         do k = 1, n
            normal0(k) = rng%normal()*sqrt_dt
         end do
         do k = 1, n
            normal1(k) = rng%normal()*sqrt_dt
         end do
         old_sigma = sigma
         source = regimes
         qvar = qvar + old_sigma**2*dt
         do r = 1, 2
            idx = pack([(k, k=1, n)], source == r)
            if (size(idx) == 0) cycle
            associate (d => params%regimes(r))
               st = evaluate_risk_neutral_state(params, eq, horizon, old_sigma(idx), r)
               if (any(st%transition_intensity*dt > 0.25_dp)) &
                  error stop 'transition intensity is too large for the selected Monte Carlo time step'
               log_return(idx) = log_return(idx) + (-0.5_dp*old_sigma(idx)**2 - st%transition_intensity* &
                                                    st%arithmetic_jump_mean)*dt + old_sigma(idx)*normal0(idx)
               log_sigma(idx) = log_sigma(idx) + (st%volatility_drift/old_sigma(idx) - 0.5_dp*d%vartheta2())*dt + &
                                d%beta*normal0(idx) + d%volvol*normal1(idx)
            end associate
            mean = st%mean_log_jump
            do j = 1, size(idx)
               prob = -expm1_(-st%transition_intensity(j)*dt)
               if (rng%uniform() < prob) then
                  if (mean /= 0.0_dp) log_return(idx(j)) = log_return(idx(j)) + sign(1.0_dp, mean)*abs(mean)* &
                                                           (-log(1.0_dp - rng%uniform()))
                  regimes(idx(j)) = 3 - r
               end if
            end do
         end do
         sigma = exp(log_sigma)
         if (.not. all(is_finite(log_return)) .or. .not. all(is_finite(sigma)) .or. any(sigma <= 0.0_dp) .or. &
             .not. all(is_finite(qvar)) .or. any(qvar < 0.0_dp)) error stop 'invalid state encountered in Q simulation'
      end do
   contains
      pure real(dp) function expm1_(x)
         real(dp), intent(in) :: x
         real(dp) :: u
         u = exp(x)
         if (u == 1.0_dp) then
            expm1_ = x
         else
            expm1_ = (u - 1.0_dp)*x/log(u)
         end if
      end function expm1_
   end subroutine simulate_interval

   !> terminal sample under the induced Q dynamics (simulate_regime_switch_logsv_terminal)
   function simulate_regime_switch_logsv_terminal(params, ttm, initial_regime, nb_path, nb_steps_per_year, seed, eq) &
      result(sample)
      type(regime_switch_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      integer, intent(in), optional :: initial_regime, nb_path, nb_steps_per_year, seed
      type(equilibrium_solution_t), intent(in), optional :: eq
      type(regime_terminal_sample_t) :: sample
      type(equilibrium_solution_t) :: e
      type(rng_t) :: rng
      integer :: n, spy, sd, r
      n = 100000; spy = 360; sd = 7; r = params%initial_regime
      if (present(nb_path)) n = nb_path
      if (present(nb_steps_per_year)) spy = nb_steps_per_year
      if (present(seed)) sd = seed
      if (present(initial_regime)) r = initial_regime
      if (.not. is_finite(ttm) .or. ttm <= 0.0_dp) error stop 'ttm must be finite and positive'
      if (ttm > params%risk_premia%agent_horizon) error stop 'ttm must be no greater than agent_horizon'
      if (n < 2 .or. spy < 1 .or. sd < 0) error stop 'nb_path >= 2, nb_steps_per_year >= 1 and seed >= 0 required'
      if (present(eq)) then
         e = eq
      else
         e = solve_regime_switch_equilibrium(params)
      end if
      call rng%seed(sd)
      allocate (sample%log_forward_return(n), sample%sigma(n), sample%qvar(n), sample%regime(n))
      sample%log_forward_return = 0.0_dp
      sample%sigma = params%sigma0
      sample%qvar = 0.0_dp
      sample%regime = r
      call simulate_interval(params, e, sample%log_forward_return, sample%sigma, sample%qvar, sample%regime, 0.0_dp, ttm, &
                             spy, rng)
   end function simulate_regime_switch_logsv_terminal

   !> chain prices and standard errors from one sequential state-conditional path set
   subroutine regime_switch_logsv_mc_chain_pricer(params, chain, prices, stderrs, initial_regime, nb_path, &
                                                  nb_steps_per_year, seed, eq)
      type(regime_switch_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      type(vec_t), allocatable, intent(out) :: prices(:), stderrs(:)
      integer, intent(in), optional :: initial_regime, nb_path, nb_steps_per_year, seed
      type(equilibrium_solution_t), intent(in), optional :: eq
      type(equilibrium_solution_t) :: e
      type(rng_t) :: rng
      real(dp), allocatable :: x(:), sigma(:), qvar(:)
      integer, allocatable :: regimes(:)
      real(dp) :: time0
      integer :: n, spy, sd, r, i, m
      n = 100000; spy = 360; sd = 7; r = params%initial_regime
      if (present(nb_path)) n = nb_path
      if (present(nb_steps_per_year)) spy = nb_steps_per_year
      if (present(seed)) sd = seed
      if (present(initial_regime)) r = initial_regime
      call validate_chain(params, chain)
      if (present(eq)) then
         e = eq
      else
         e = solve_regime_switch_equilibrium(params)
      end if
      call rng%seed(sd)
      allocate (x(n), sigma(n), qvar(n), regimes(n), prices(size(chain%ttms)), stderrs(size(chain%ttms)))
      x = 0.0_dp
      sigma = params%sigma0
      qvar = 0.0_dp
      regimes = r
      time0 = 0.0_dp
      do i = 1, size(chain%ttms)
         call simulate_interval(params, e, x, sigma, qvar, regimes, time0, chain%ttms(i) - time0, spy, rng)
         m = size(chain%strikes_ttms(i)%v)
         allocate (prices(i)%v(m), stderrs(i)%v(m))
         call compute_mc_vars_payoff(x, qvar, chain%ttms(i), chain%forwards(i), chain%strikes_ttms(i)%v, &
                                     chain%optiontypes_ttms(i)%v, prices(i)%v, stderrs(i)%v, chain%discfactors(i))
         time0 = chain%ttms(i)
      end do
   end subroutine regime_switch_logsv_mc_chain_pricer

end module svm_regime_logsv
