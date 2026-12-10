!> Monte Carlo simulation of the LogSV model: terminal log-return, volatility and
!> quadratic variance by the scheme of Corollary 3.5, Eq. (3.59), of Sepp and Rakhmonov
!> (2024), with the explicit Euler step on the log-volatility L_t = ln sigma_t.
!>
!> Translates stochvolmodels/models/logsv/simulation.py, simulate_vol_paths of
!> pricers/logsv_pricer.py and LogSvModel.simulate_paths of models/logsv/model.py.
!> Normal draws use svm_random, which reproduces numpy.random.RandomState, so that a
!> seeded Fortran run uses exactly the normals of the Python code for the same seed.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_simulation
   use svm_kinds, only: dp
   use svm_utils, only: set_time_grid
   use svm_random, only: rng_t, rng_normal
   use svm_logsv_params, only: logsv_params_t
   implicit none
   private

   !> fixed random tape for one observation interval: w(nb_path, nb_steps) standard normals
   type, public :: random_block_t
      real(dp), allocatable :: w0(:, :), w1(:, :)
      real(dp) :: dt = 0.0_dp
   end type random_block_t

   !> simulated paths on an observation grid: arrays are (n_paths, n_times)
   type, public :: logsv_paths_t
      real(dp), allocatable :: observation_times(:)
      real(dp), allocatable :: assets(:, :)
      real(dp), allocatable :: log_returns(:, :)
      real(dp), allocatable :: sigma(:, :)
      real(dp), allocatable :: quadratic_variance(:, :)
      integer :: failed_path_count = 0
   end type logsv_paths_t

   public :: simulate_logsv_x_vol_terminal, get_randoms_for_chain_valuation, simulate_vol_paths
   public :: logsv_simulate_paths

contains

   !> advance (x, sigma, qvar) over ttm. With w0/w1 (standard normals, shape
   !> (nb_path, nb_steps)) and dt given, those draws are used; otherwise
   !> int(ttm*nb_steps_per_year)+1 steps are drawn from rng (or the global generator),
   !> the whole W0 matrix first and then W1, as in the Python kernel.
   subroutine simulate_logsv_x_vol_terminal(ttm, x, sigma, qvar, theta, kappa1, kappa2, beta, volvol, &
                                            vol_backbone_eta, is_spot_measure, nb_steps_per_year, w0, w1, dt, rng)
      real(dp), intent(in) :: ttm
      real(dp), intent(inout) :: x(:), sigma(:), qvar(:)
      real(dp), intent(in) :: theta, kappa1, kappa2, beta, volvol
      real(dp), intent(in), optional :: vol_backbone_eta
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: nb_steps_per_year
      real(dp), intent(in), optional :: w0(:, :), w1(:, :), dt
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: z0(:, :), z1(:, :)
      real(dp) :: eta, eta2, alpha, adj, vartheta2, dt_, sdt, s2dt
      integer :: steps, nspy, nb_path, t, p
      logical :: spot
      real(dp), allocatable :: vol_var(:)
      eta = 1.0_dp; spot = .true.; nspy = 360
      if (present(vol_backbone_eta)) eta = vol_backbone_eta
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(nb_steps_per_year)) nspy = nb_steps_per_year
      nb_path = size(x)
      if (present(w0) .and. present(w1)) then
         if (.not. present(dt)) error stop 'simulate_logsv_x_vol_terminal: dt required with supplied randoms'
         dt_ = dt
         steps = size(w0, 2)
      else
         call set_time_grid(ttm, nspy, steps, dt_)
         allocate (z0(nb_path, steps), z1(nb_path, steps))
         call rng_normal(z0, rng)
         call rng_normal(z1, rng)
      end if
      sdt = sqrt(dt_)
      if (spot) then
         alpha = -1.0_dp; adj = 0.0_dp
      else
         alpha = 1.0_dp; adj = beta*eta
      end if
      vartheta2 = beta*beta + volvol*volvol
      eta2 = eta*eta
      vol_var = log(sigma)
      if (present(w0) .and. present(w1)) then
         do t = 1, steps
            do p = 1, nb_path
               call step(w0(p, t)*sdt, w1(p, t)*sdt, p)
            end do
         end do
      else
         do t = 1, steps
            do p = 1, nb_path
               call step(z0(p, t)*sdt, z1(p, t)*sdt, p)
            end do
         end do
      end if
   contains
      subroutine step(dw0, dw1, p)
         real(dp), intent(in) :: dw0, dw1
         integer, intent(in) :: p
         real(dp) :: s
         s = sigma(p)
         s2dt = eta2*s*s*dt_
         x(p) = x(p) + alpha*0.5_dp*s2dt + eta*s*dw0
         vol_var(p) = vol_var(p) + ((kappa1*theta/s - kappa1) + kappa2*(theta - s) + adj*s - 0.5_dp*vartheta2)*dt_ &
                      + beta*dw0 + volvol*dw1
         sigma(p) = exp(vol_var(p))
         qvar(p) = qvar(p) + 0.5_dp*(s2dt + eta2*sigma(p)*sigma(p)*dt_)
      end subroutine step
   end subroutine simulate_logsv_x_vol_terminal

   !> fixed random tapes per observation interval from a RandomState-equivalent generator
   !> with the given seed: W0 matrix then W1 matrix for each interval
   function get_randoms_for_chain_valuation(ttms, nb_path, nb_steps_per_year, seed) result(blocks)
      real(dp), intent(in) :: ttms(:)
      integer, intent(in) :: nb_path
      integer, intent(in), optional :: nb_steps_per_year, seed
      type(random_block_t), allocatable :: blocks(:)
      type(rng_t) :: rng
      integer :: i, steps, nspy, sd
      real(dp) :: ttm0
      nspy = 360; sd = 10
      if (present(nb_steps_per_year)) nspy = nb_steps_per_year
      if (present(seed)) sd = seed
      call rng%seed(sd)
      allocate (blocks(size(ttms)))
      ttm0 = 0.0_dp
      do i = 1, size(ttms)
         call set_time_grid(ttms(i) - ttm0, nspy, steps, blocks(i)%dt)
         allocate (blocks(i)%w0(nb_path, steps), blocks(i)%w1(nb_path, steps))
         call rng_normal(blocks(i)%w0, rng)
         call rng_normal(blocks(i)%w1, rng)
         ttm0 = ttms(i)
      end do
   end function get_randoms_for_chain_valuation

   !> volatility paths on [0, ttm]: sigma_t(nb_path, 0:nb_steps), explicit Euler on ln sigma
   subroutine simulate_vol_paths(params, ttm, nb_path, sigma_t, grid_t, is_spot_measure, nb_steps_per_year, &
                                 brownians, rng)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      integer, intent(in) :: nb_path
      real(dp), allocatable, intent(out) :: sigma_t(:, :), grid_t(:)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: nb_steps_per_year
      real(dp), intent(in), optional :: brownians(:, :)   !< sqrt(dt)-scaled increments (nb_path, nb_steps)
      type(rng_t), intent(inout), optional :: rng
      real(dp), allocatable :: w(:, :), vol_var(:), s(:)
      real(dp) :: dt, adj, vartheta2, vartheta
      integer :: steps, nspy, t
      nspy = 360
      if (present(nb_steps_per_year)) nspy = nb_steps_per_year
      call set_time_grid(ttm, nspy, steps, dt, grid_t)
      if (present(brownians)) then
         w = brownians
      else
         allocate (w(nb_path, steps))
         call rng_normal(w, rng)
         w = sqrt(dt)*w
      end if
      adj = 0.0_dp
      if (present(is_spot_measure)) then
         if (.not. is_spot_measure) adj = params%beta
      end if
      vartheta2 = params%vartheta2()
      vartheta = sqrt(vartheta2)
      allocate (sigma_t(nb_path, 0:steps))
      s = [(params%sigma0, t=1, nb_path)]
      vol_var = log(s)
      sigma_t(:, 0) = s
      do t = 1, steps
         vol_var = vol_var + ((params%kappa1*params%theta/s - params%kappa1) + params%kappa2*(params%theta - s) &
                              + adj*s - 0.5_dp*vartheta2)*dt + vartheta*w(:, t)
         s = exp(vol_var)
         sigma_t(:, t) = s
      end do
   end subroutine simulate_vol_paths

   !> simulate paths of the zero-drift asset, sigma and integrated variance on an
   !> observation grid starting at zero (LogSvModel.simulate_paths); is_spot_measure
   !> selects Q_MMA (true) or Q_INVERSE (false)
   function logsv_simulate_paths(params, observation_times, spot0, n_paths, steps_per_year, seed, &
                                 is_spot_measure) result(paths)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: observation_times(:), spot0
      integer, intent(in) :: n_paths, steps_per_year, seed
      logical, intent(in), optional :: is_spot_measure
      type(logsv_paths_t) :: paths
      type(random_block_t), allocatable :: blocks(:)
      real(dp), allocatable :: x(:), sigma(:), qvar(:)
      integer :: nt, i, p
      logical :: spot
      spot = .true.
      if (present(is_spot_measure)) spot = is_spot_measure
      nt = size(observation_times)
      if (nt < 2 .or. observation_times(1) /= 0.0_dp) error stop 'observation_times must begin at zero'
      if (any(observation_times(2:) - observation_times(:nt - 1) <= 0.0_dp)) &
         error stop 'observation_times must strictly increase'
      if (spot .and. params%kappa2 < params%beta) &
         error stop 'Q_MMA requires the true-martingale condition kappa2 >= beta'
      if (.not. spot .and. params%kappa2 < 2.0_dp*params%beta) &
         error stop 'Q_INVERSE requires the true-martingale condition kappa2 >= 2 * beta'
      blocks = get_randoms_for_chain_valuation(observation_times(2:), n_paths, steps_per_year, seed)
      paths%observation_times = observation_times
      allocate (paths%log_returns(n_paths, nt), paths%sigma(n_paths, nt), paths%quadratic_variance(n_paths, nt))
      paths%log_returns(:, 1) = 0.0_dp
      paths%sigma(:, 1) = params%sigma0
      paths%quadratic_variance(:, 1) = 0.0_dp
      x = [(0.0_dp, p=1, n_paths)]
      sigma = [(params%sigma0, p=1, n_paths)]
      qvar = x
      do i = 2, nt
         call simulate_logsv_x_vol_terminal(observation_times(i) - observation_times(i - 1), x, sigma, qvar, &
                                            params%theta, params%kappa1, params%kappa2, params%beta, params%volvol, &
                                            vol_backbone_eta=1.0_dp, is_spot_measure=spot, &
                                            w0=blocks(i - 1)%w0, w1=blocks(i - 1)%w1, dt=blocks(i - 1)%dt)
         paths%log_returns(:, i) = x
         paths%sigma(:, i) = sigma
         paths%quadratic_variance(:, i) = qvar
      end do
      paths%assets = spot0*exp(paths%log_returns)
      paths%failed_path_count = 0
      do p = 1, n_paths
         if (any(paths%assets(p, :) /= paths%assets(p, :)) .or. any(paths%assets(p, :) <= 0.0_dp) .or. &
             any(paths%sigma(p, :) /= paths%sigma(p, :)) .or. any(paths%sigma(p, :) <= 0.0_dp) .or. &
             any(paths%quadratic_variance(p, :) < 0.0_dp)) paths%failed_path_count = paths%failed_path_count + 1
      end do
   end function logsv_simulate_paths

end module svm_logsv_simulation
