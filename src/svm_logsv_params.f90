!> Parameters of the log-normal stochastic volatility model with quadratic drift
!> (Karasinski-Sepp LogSV), Eq. (3.12) of Sepp and Rakhmonov (2024):
!>
!>    dsigma_t = (kappa1 + kappa2 sigma_t)(theta - sigma_t) dt
!>               + beta sigma_t dW0_t + volvol sigma_t dW1_t.
!>
!> Translates stochvolmodels/models/logsv/params.py (classical model, H = 1/2).
!> An optional deterministic piecewise-constant loading eta on the price diffusion
!> (the "vol backbone") is indexed by maturity knots.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_params
   use svm_kinds, only: dp
   use svm_utils, only: find_nearest, searchsorted_left
   implicit none
   private

   type, public :: logsv_params_t
      real(dp) :: sigma0 = 0.2_dp
      real(dp) :: theta = 0.2_dp
      real(dp) :: kappa1 = 1.0_dp
      real(dp) :: kappa2 = 2.5_dp
      real(dp) :: beta = -1.0_dp
      real(dp) :: volvol = 1.0_dp
      real(dp), allocatable :: backbone_ttms(:)   !< knots of the vol backbone
      real(dp), allocatable :: backbone_etas(:)   !< loading eta on (T_{i-1}, T_i]
   contains
      procedure :: kappa => p_kappa
      procedure :: theta2 => p_theta2
      procedure :: vartheta2 => p_vartheta2
      procedure :: vartheta => p_vartheta
      procedure :: rho => p_rho
      procedure :: gamma => p_gamma
      procedure :: eta => p_eta
      procedure :: has_backbone => p_has_backbone
      procedure :: set_vol_backbone => p_set_vol_backbone
      procedure :: get_vol_backbone_eta => p_get_eta
      procedure :: get_vol_backbone_etas => p_get_etas
      procedure :: to_str => p_to_str
   end type logsv_params_t

   public :: logsv_params, backbone_schedule

contains

   !> constructor; a missing kappa2 maps to kappa1/theta (pure quadratic drift)
   function logsv_params(sigma0, theta, kappa1, kappa2, beta, volvol) result(p)
      real(dp), intent(in), optional :: sigma0, theta, kappa1, kappa2, beta, volvol
      type(logsv_params_t) :: p
      if (present(sigma0)) p%sigma0 = sigma0
      if (present(theta)) p%theta = theta
      if (present(kappa1)) p%kappa1 = kappa1
      if (present(beta)) p%beta = beta
      if (present(volvol)) p%volvol = volvol
      if (present(kappa2)) then
         p%kappa2 = kappa2
      else
         p%kappa2 = p%kappa1/p%theta
      end if
   end function logsv_params

   !> effective mean reversion kappa = kappa1 + kappa2 theta, Eq. (3.32)
   pure real(dp) function p_kappa(self)
      class(logsv_params_t), intent(in) :: self
      p_kappa = self%kappa1 + self%kappa2*self%theta
   end function p_kappa

   pure real(dp) function p_theta2(self)
      class(logsv_params_t), intent(in) :: self
      p_theta2 = self%theta*self%theta
   end function p_theta2

   !> total variance of volatility vartheta^2 = beta^2 + volvol^2, Eq. (3.13)
   pure real(dp) function p_vartheta2(self)
      class(logsv_params_t), intent(in) :: self
      p_vartheta2 = self%beta*self%beta + self%volvol*self%volvol
   end function p_vartheta2

   pure real(dp) function p_vartheta(self)
      class(logsv_params_t), intent(in) :: self
      p_vartheta = sqrt(self%vartheta2())
   end function p_vartheta

   !> price-volatility correlation beta/vartheta
   pure real(dp) function p_rho(self)
      class(logsv_params_t), intent(in) :: self
      p_rho = self%beta/self%vartheta()
   end function p_rho

   !> kappa1/theta, the quadratic rate of the pure quadratic drift
   pure real(dp) function p_gamma(self)
      class(logsv_params_t), intent(in) :: self
      p_gamma = self%kappa1/self%theta
   end function p_gamma

   !> exponent of the steady-state density, Eq. (3.38)
   pure real(dp) function p_eta(self)
      class(logsv_params_t), intent(in) :: self
      p_eta = 2.0_dp*(self%kappa2*self%theta - self%kappa1)/self%vartheta2() - 1.0_dp
   end function p_eta

   pure logical function p_has_backbone(self)
      class(logsv_params_t), intent(in) :: self
      p_has_backbone = allocated(self%backbone_ttms)
   end function p_has_backbone

   subroutine p_set_vol_backbone(self, ttms, etas)
      class(logsv_params_t), intent(inout) :: self
      real(dp), intent(in) :: ttms(:), etas(:)
      if (size(ttms) /= size(etas)) error stop 'vol backbone: knots and loadings differ in size'
      self%backbone_ttms = ttms
      self%backbone_etas = etas
   end subroutine p_set_vol_backbone

   !> loading at the nearest knot at or beyond tau; 1 without a backbone
   real(dp) function p_get_eta(self, tau) result(eta)
      class(logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: tau
      real(dp) :: knot
      integer :: i
      eta = 1.0_dp
      if (.not. self%has_backbone()) return
      knot = find_nearest(self%backbone_ttms, tau, is_equal_or_largest=.true.)
      do i = 1, size(self%backbone_ttms)
         if (self%backbone_ttms(i) == knot) eta = self%backbone_etas(i)
      end do
   end function p_get_eta

   function p_get_etas(self, ttms) result(etas)
      class(logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: ttms(:)
      real(dp) :: etas(size(ttms))
      integer :: i
      do i = 1, size(ttms)
         etas(i) = self%get_vol_backbone_eta(ttms(i))
      end do
   end function p_get_etas

   function p_to_str(self) result(s)
      class(logsv_params_t), intent(in) :: self
      character(len=:), allocatable :: s
      character(len=200) :: buf
      write (buf, '(6(a,f0.4))') 'sigma0=', self%sigma0, ', theta=', self%theta, ', kappa1=', self%kappa1, &
         ', kappa2=', self%kappa2, ', beta=', self%beta, ', volvol=', self%volvol
      s = trim(buf)
   end function p_to_str

   !> merge observation times with changes in the backbone loading and return the
   !> loading that applies on each interval ending at those times (_backbone_schedule)
   subroutine backbone_schedule(params, observation_times, times, etas)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: observation_times(:)
      real(dp), allocatable, intent(out) :: times(:), etas(:)
      real(dp), allocatable :: knots(:), loads(:), changes(:), merged(:)
      integer :: i, n, j
      if (.not. params%has_backbone()) then
         times = observation_times
         allocate (etas(size(times)))
         etas = 1.0_dp
         return
      end if
      knots = params%backbone_ttms
      loads = params%backbone_etas
      n = size(knots)
      if (n == 0 .or. knots(1) < 0.0_dp .or. any(loads <= 0.0_dp)) &
         error stop 'backbone requires increasing nonnegative knots and positive finite loadings'
      if (n > 1) then
         if (any(knots(2:) - knots(:n - 1) <= 0.0_dp)) error stop 'backbone knots must increase'
      end if
      allocate (changes(0))
      do i = 1, n - 1
         if (loads(i) /= loads(i + 1) .and. knots(i) > 0.0_dp .and. &
             knots(i) < observation_times(size(observation_times))) changes = [changes, knots(i)]
      end do
      ! union of observation times and changes
      allocate (merged(0))
      merged = [observation_times, changes]
      call sort_unique(merged)
      times = merged
      allocate (etas(size(times)))
      do i = 1, size(times)
         j = min(searchsorted_left(knots, times(i)), n)
         etas(i) = loads(j)
      end do
   end subroutine backbone_schedule

   subroutine sort_unique(x)
      real(dp), allocatable, intent(inout) :: x(:)
      real(dp) :: tmp
      integer :: i, j, n
      n = size(x)
      do i = 2, n
         tmp = x(i); j = i - 1
         do while (j >= 1)
            if (x(j) <= tmp) exit
            x(j + 1) = x(j); j = j - 1
         end do
         x(j + 1) = tmp
      end do
      j = 0
      do i = 1, n
         if (j == 0) then
            j = 1
         else if (x(i) /= x(j)) then
            j = j + 1; x(j) = x(i)
         end if
      end do
      x = x(1:j)
   end subroutine sort_unique

end module svm_logsv_params
