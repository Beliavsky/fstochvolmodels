!> Discrete threshold-volatility (TGARCH) recursion, a model of its own rather than a
!> discretization of LogSV. Over a step dt with standard normal z and w = (|z| - m1)/s1:
!>
!>    log S += (r + gamma(sigma) sigma - sigma^2/2) dt + sigma sqrt(dt) z,
!>    sigma += drift(sigma) dt + sigma sqrt(dt) (beta z + eps w),   floored at 1e-6,
!>
!> under the physical measure P, the exact finite-step pricing law Q_EXACT (z shifted and
!> scaled by the variance-preference kernel) or the limiting law Q_LIMIT with hatted drift.
!>
!> Translates models/tgarch/{params,simulation,model}.py. Python draws from numpy's PCG64
!> generator in blocks of chunk_steps; this port uses svm_random with the same antithetic
!> layout (first half draws, second half their negatives, a singleton last), so terminal
!> samples agree statistically, not bitwise.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_tgarch
   use svm_kinds, only: dp, is_finite
   use svm_random, only: rng_t
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
   real(dp), parameter, public :: TGARCH_M1 = sqrt(2.0_dp/pi)               !< E|Z|
   real(dp), parameter, public :: TGARCH_S1 = sqrt(1.0_dp - 2.0_dp/pi)      !< sd |Z|
   real(dp), parameter, public :: TGARCH_SIGMA_FLOOR = 1.0e-6_dp
   integer, parameter, public :: TGARCH_P = 1, TGARCH_Q_EXACT = 2, TGARCH_Q_LIMIT = 3

   !> TgarchParams
   type, public :: tgarch_params_t
      real(dp) :: theta = 0.2_dp, kappa1 = 1.0_dp, kappa2 = 0.0_dp, beta = 0.0_dp, eps = 0.1_dp, sigma0 = 0.2_dp
      real(dp) :: r = 0.0_dp, gamma0 = 0.0_dp, gamma1 = 0.0_dp, eta0 = 0.0_dp, eta1 = 0.0_dp, spot0 = 1.0_dp
   contains
      procedure :: vartheta => tp_vartheta
      procedure :: d0 => tp_d0
      procedure :: d1 => tp_d1
      procedure :: d2 => tp_d2
      procedure :: gamma => tp_gamma
      procedure :: eta => tp_eta
      procedure :: drift => tp_drift
   end type tgarch_params_t

   !> TgarchLimitParams: hatted drift of the limit-Q recursion
   type, public :: tgarch_limit_params_t
      real(dp) :: kappa1_hat = 0.0_dp, kappa2_hat = 0.0_dp, theta_hat = 0.0_dp, d0 = 0.0_dp, d1_hat = 0.0_dp
      real(dp) :: lambda0_bar = 0.0_dp, lambda1_bar = 0.0_dp, vartheta = 0.0_dp
   contains
      procedure :: drift => tl_drift
   end type tgarch_limit_params_t

   !> initial and terminal observations of a terminal simulation
   type, public :: tgarch_terminal_t
      real(dp) :: dt = 0.0_dp
      integer :: n_steps = 0
      real(dp), allocatable :: spot(:), log_spot(:), sigma(:)
      integer :: floor_hits = 0, spot_overflow_count = 0
      logical :: has_log_weights = .false.
      real(dp), allocatable :: log_weights(:)     !< raw log(dQ_EXACT/dP) on P paths
      real(dp) :: effective_sample_size = 0.0_dp, ess_fraction = 0.0_dp
      logical :: low_ess = .false.
   end type tgarch_terminal_t

   public :: new_tgarch_params, tgarch_limit_from_drift_coefficients, derive_tgarch_limit_params
   public :: tgarch_step_grid, tgarch_exact_q_law, tgarch_simulate_terminal, tgarch_effective_sample_size

contains

   pure real(dp) function tp_vartheta(self)
      class(tgarch_params_t), intent(in) :: self
      tp_vartheta = hypot(self%beta, self%eps)
   end function tp_vartheta

   pure real(dp) function tp_d0(self)
      class(tgarch_params_t), intent(in) :: self
      tp_d0 = self%kappa1*self%theta
   end function tp_d0

   pure real(dp) function tp_d1(self)
      class(tgarch_params_t), intent(in) :: self
      tp_d1 = self%kappa2*self%theta - self%kappa1
   end function tp_d1

   pure real(dp) function tp_d2(self)
      class(tgarch_params_t), intent(in) :: self
      tp_d2 = -self%kappa2
   end function tp_d2

   elemental real(dp) function tp_gamma(self, sigma)
      class(tgarch_params_t), intent(in) :: self
      real(dp), intent(in) :: sigma
      tp_gamma = self%gamma0 + self%gamma1*sigma
   end function tp_gamma

   elemental real(dp) function tp_eta(self, sigma)
      class(tgarch_params_t), intent(in) :: self
      real(dp), intent(in) :: sigma
      tp_eta = self%eta0 + self%eta1*sigma
   end function tp_eta

   elemental real(dp) function tp_drift(self, sigma)
      class(tgarch_params_t), intent(in) :: self
      real(dp), intent(in) :: sigma
      tp_drift = (self%kappa1 + self%kappa2*sigma)*(self%theta - sigma)
   end function tp_drift

   elemental real(dp) function tl_drift(self, sigma)
      class(tgarch_limit_params_t), intent(in) :: self
      real(dp), intent(in) :: sigma
      tl_drift = self%d0 + self%d1_hat*sigma - self%kappa2_hat*sigma*sigma
   end function tl_drift

   !> validated TgarchParams
   function new_tgarch_params(theta, kappa1, kappa2, beta, eps, sigma0, r, gamma0, gamma1, eta0, eta1, spot0) result(p)
      real(dp), intent(in) :: theta, kappa1, kappa2, beta, eps, sigma0
      real(dp), intent(in), optional :: r, gamma0, gamma1, eta0, eta1, spot0
      type(tgarch_params_t) :: p
      p = tgarch_params_t(theta=theta, kappa1=kappa1, kappa2=kappa2, beta=beta, eps=eps, sigma0=sigma0)
      if (present(r)) p%r = r
      if (present(gamma0)) p%gamma0 = gamma0
      if (present(gamma1)) p%gamma1 = gamma1
      if (present(eta0)) p%eta0 = eta0
      if (present(eta1)) p%eta1 = eta1
      if (present(spot0)) p%spot0 = spot0
      if (.not. all(is_finite([p%theta, p%kappa1, p%kappa2, p%beta, p%eps, p%sigma0, p%r, p%gamma0, p%gamma1, &
                                p%eta0, p%eta1, p%spot0]))) error stop 'TGARCH parameters must be finite'
      if (p%theta <= 0.0_dp .or. p%kappa1 <= 0.0_dp .or. p%eps <= 0.0_dp .or. p%sigma0 <= 0.0_dp .or. &
          p%spot0 <= 0.0_dp) error stop 'theta, kappa1, eps, sigma0 and spot0 must be strictly positive'
      if (p%kappa2 < 0.0_dp) error stop 'kappa2 must be non-negative'
   end function new_tgarch_params

   !> stable hatted factorization from the drift polynomial (TgarchLimitParams.from_drift_coefficients)
   function tgarch_limit_from_drift_coefficients(d0, d1_hat, kappa2_hat, lambda0_bar, lambda1_bar, vartheta) result(l)
      real(dp), intent(in) :: d0, d1_hat, kappa2_hat, lambda0_bar, lambda1_bar, vartheta
      type(tgarch_limit_params_t) :: l
      real(dp) :: disc, implied_d0, implied_d1
      if (.not. all(is_finite([d0, d1_hat, kappa2_hat, lambda0_bar, lambda1_bar, vartheta]))) &
         error stop 'TGARCH limit parameters must be finite'
      if (d0 <= 0.0_dp) error stop 'd0 must be strictly positive'
      if (kappa2_hat < 0.0_dp) error stop 'kappa2_hat must be non-negative'
      if (vartheta <= 0.0_dp) error stop 'vartheta must be strictly positive'
      if (kappa2_hat == 0.0_dp) then
         if (d1_hat >= 0.0_dp) error stop 'kappa2_hat=0 requires d1_hat<0 for a mean-reverting limit'
         l%kappa1_hat = -d1_hat
         l%theta_hat = d0/l%kappa1_hat
      else
         disc = sqrt(d1_hat*d1_hat + 4.0_dp*kappa2_hat*d0)
         if (d1_hat >= 0.0_dp) then
            l%theta_hat = (d1_hat + disc)/(2.0_dp*kappa2_hat)
         else
            l%theta_hat = 2.0_dp*d0/(disc - d1_hat)
         end if
         l%kappa1_hat = d0/l%theta_hat
      end if
      l%kappa2_hat = kappa2_hat
      l%d0 = d0
      l%d1_hat = d1_hat
      l%lambda0_bar = lambda0_bar
      l%lambda1_bar = lambda1_bar
      l%vartheta = vartheta
      if (l%kappa1_hat <= 0.0_dp .or. l%theta_hat <= 0.0_dp) error stop 'kappa1_hat and theta_hat must be positive'
      implied_d0 = l%kappa1_hat*l%theta_hat
      implied_d1 = l%kappa2_hat*l%theta_hat - l%kappa1_hat
      if (abs(implied_d0 - l%d0) > 5.0e-11_dp*max(1.0_dp, abs(l%d0), abs(implied_d0))) &
         error stop 'inconsistent limit parameters: d0 != kappa1_hat * theta_hat'
      if (abs(implied_d1 - l%d1_hat) > 5.0e-11_dp*max(1.0_dp, abs(l%d1_hat), abs(implied_d1))) &
         error stop 'inconsistent limit parameters: d1_hat != kappa2_hat * theta_hat - kappa1_hat'
   end function tgarch_limit_from_drift_coefficients

   !> map the pricing-kernel coefficients into the hatted limit-Q drift
   function derive_tgarch_limit_params(p) result(l)
      type(tgarch_params_t), intent(in) :: p
      type(tgarch_limit_params_t) :: l
      real(dp) :: lambda_intercept, lambda_slope, kappa2_hat
      lambda_intercept = -p%beta*p%gamma0 + p%eps*TGARCH_M1*p%eta0/TGARCH_S1
      lambda_slope = -p%beta*p%gamma1 + p%eps*TGARCH_M1*p%eta1/TGARCH_S1
      kappa2_hat = p%kappa2 - lambda_slope
      if (kappa2_hat < 0.0_dp) error stop 'derived kappa2_hat is negative; the Q limit is not well posed'
      l = tgarch_limit_from_drift_coefficients(p%d0(), p%d1() + lambda_intercept, kappa2_hat, p%gamma1, &
                                               -(TGARCH_M1/TGARCH_S1)*p%eta1, p%vartheta())
   end function derive_tgarch_limit_params

   !> equal steps of size maturity / ceil(maturity / max_dt)
   subroutine tgarch_step_grid(horizon, max_dt, n_steps, dt)
      real(dp), intent(in) :: horizon, max_dt
      integer, intent(out) :: n_steps
      real(dp), intent(out) :: dt
      if (.not. is_finite(horizon) .or. horizon <= 0.0_dp) error stop 'maturity must be strictly positive'
      if (.not. is_finite(max_dt) .or. max_dt <= 0.0_dp) error stop 'max_dt must be strictly positive'
      n_steps = max(1, ceiling(horizon/max_dt - 2.0e-14_dp))
      dt = horizon/real(n_steps, dp)
   end subroutine tgarch_step_grid

   !> exact finite-step Q law of z: mean and variance per path
   subroutine tgarch_exact_q_law(sigma, dt, p, mean, variance)
      real(dp), intent(in) :: sigma(:), dt
      type(tgarch_params_t), intent(in) :: p
      real(dp), intent(out) :: mean(:), variance(:)
      real(dp) :: denominator(size(sigma)), sqrt_dt
      sqrt_dt = sqrt(dt)
      denominator = 1.0_dp - 2.0_dp*sqrt_dt*p%eta(sigma)
      if (any(denominator <= 0.0_dp) .or. .not. all(is_finite(denominator))) &
         error stop 'the exact-Q kernel is inadmissible: 1 - 2 sqrt(dt) eta(sigma) must be positive on every path'
      variance = 1.0_dp/denominator
      mean = -sqrt_dt*p%gamma(sigma) - 0.5_dp*sigma*sqrt_dt*(variance - 1.0_dp)
   end subroutine tgarch_exact_q_law

   !> (sum w)^2 / sum w^2 of self-normalized weights exp(log_weights)
   real(dp) function tgarch_effective_sample_size(log_weights) result(ess)
      real(dp), intent(in) :: log_weights(:)
      real(dp), allocatable :: scaled(:)
      real(dp) :: denominator
      scaled = exp(log_weights - maxval(log_weights))
      denominator = dot_product(scaled, scaled)
      ess = sum(scaled)**2
      if (denominator == 0.0_dp .or. .not. is_finite(ess)) error stop 'could not compute a finite effective sample size'
      ess = ess/denominator
   end function tgarch_effective_sample_size

   !> simulate terminal spot, log spot and volatility under measure (TGARCH_P, TGARCH_Q_EXACT or
   !> TGARCH_Q_LIMIT); track_log_weights accumulates raw log(dQ_EXACT/dP) on P paths
   function tgarch_simulate_terminal(p, measure, maturity, max_dt, n_paths, seed, limit_params, track_log_weights, &
                                     chunk_steps) result(res)
      type(tgarch_params_t), intent(in) :: p
      integer, intent(in) :: measure, n_paths, seed
      real(dp), intent(in) :: maturity, max_dt
      type(tgarch_limit_params_t), intent(in), optional :: limit_params
      logical, intent(in), optional :: track_log_weights
      integer, intent(in), optional :: chunk_steps
      type(tgarch_terminal_t) :: res
      type(tgarch_limit_params_t) :: limit
      type(rng_t) :: rng
      real(dp), allocatable :: sigma(:), z(:), base(:, :), q_mean(:), q_var(:), log_drift(:), sigma_drift(:), w(:), nxt(:)
      real(dp) :: sqrt_dt
      integer :: chunk, block_start, block_size, b, pairs, k
      logical :: track
      if (measure < TGARCH_P .or. measure > TGARCH_Q_LIMIT) error stop 'measure must be TGARCH_P, TGARCH_Q_EXACT or TGARCH_Q_LIMIT'
      if (n_paths < 1) error stop 'n_paths must be at least 1'
      if (seed < 0) error stop 'seed must be non-negative'
      chunk = 8
      if (present(chunk_steps)) chunk = chunk_steps
      if (chunk < 1) error stop 'chunk_steps must be at least 1'
      track = .false.
      if (present(track_log_weights)) track = track_log_weights
      if (track .and. measure /= TGARCH_P) error stop 'P-to-Q log weights can only be accumulated on P simulations'
      call tgarch_step_grid(maturity, max_dt, res%n_steps, res%dt)
      if (measure == TGARCH_Q_LIMIT) then
         if (present(limit_params)) then
            limit = limit_params
         else
            limit = derive_tgarch_limit_params(p)
         end if
         if (abs(limit%d0 - p%d0()) > 5.0e-11_dp*max(1.0_dp, abs(p%d0()), abs(limit%d0))) &
            error stop 'limit_params violates the cross-measure d0 restriction'
         if (abs(limit%vartheta - p%vartheta()) > 5.0e-11_dp*max(1.0_dp, p%vartheta(), limit%vartheta)) &
            error stop 'limit_params vartheta must match the physical diffusion scale'
      end if
      call rng%seed(seed)
      allocate (sigma(n_paths), res%log_spot(n_paths), z(n_paths), q_mean(n_paths), q_var(n_paths))
      sigma = p%sigma0
      res%log_spot = log(p%spot0)
      res%has_log_weights = track
      if (track) then
         allocate (res%log_weights(n_paths))
         res%log_weights = 0.0_dp
      end if
      sqrt_dt = sqrt(res%dt)
      pairs = n_paths/2
      do block_start = 0, res%n_steps - 1, chunk
         block_size = min(chunk, res%n_steps - block_start)
         ! antithetic block: draws for pairs and a trailing singleton, step by step
         allocate (base(n_paths, block_size))
         do b = 1, block_size
            do k = 1, pairs
               base(k, b) = rng%normal()
            end do
            if (mod(n_paths, 2) == 1) base(n_paths, b) = rng%normal()
            base(pairs + 1:2*pairs, b) = -base(1:pairs, b)
         end do
         do b = 1, block_size
            select case (measure)
            case (TGARCH_Q_EXACT)
               call tgarch_exact_q_law(sigma, res%dt, p, q_mean, q_var)
               z = q_mean + sqrt(q_var)*base(:, b)
               log_drift = p%r + p%gamma(sigma)*sigma - 0.5_dp*sigma*sigma
               sigma_drift = p%drift(sigma)
            case (TGARCH_P)
               z = base(:, b)
               log_drift = p%r + p%gamma(sigma)*sigma - 0.5_dp*sigma*sigma
               sigma_drift = p%drift(sigma)
               if (track) then
                  call tgarch_exact_q_law(sigma, res%dt, p, q_mean, q_var)
                  res%log_weights = res%log_weights - 0.5_dp*log(q_var) - &
                                    0.5_dp*((z - q_mean)*(z - q_mean)/q_var - z*z)
               end if
            case default
               z = base(:, b)
               log_drift = p%r - 0.5_dp*sigma*sigma
               sigma_drift = limit%drift(sigma)
            end select
            res%log_spot = res%log_spot + log_drift*res%dt + sigma*sqrt_dt*z
            w = (abs(z) - TGARCH_M1)/TGARCH_S1
            nxt = sigma + sigma_drift*res%dt + sigma*sqrt_dt*(p%beta*z + p%eps*w)
            res%floor_hits = res%floor_hits + count(nxt < TGARCH_SIGMA_FLOOR)
            sigma = max(nxt, TGARCH_SIGMA_FLOOR)
         end do
         deallocate (base)
         if (.not. all(is_finite(sigma)) .or. .not. all(is_finite(res%log_spot))) &
            error stop 'non-finite TGARCH state encountered'
         if (track) then
            if (.not. all(is_finite(res%log_weights))) error stop 'non-finite TGARCH log weight encountered'
         end if
      end do
      res%sigma = sigma
      res%spot = exp(min(res%log_spot, log(huge(1.0_dp))))
      res%spot_overflow_count = count(res%log_spot > log(huge(1.0_dp)))
      if (track) then
         res%effective_sample_size = tgarch_effective_sample_size(res%log_weights)
         res%ess_fraction = res%effective_sample_size/real(n_paths, dp)
         res%low_ess = res%ess_fraction < 0.2_dp
      end if
   end function tgarch_simulate_terminal

end module svm_tgarch
