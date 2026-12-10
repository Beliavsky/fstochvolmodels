!> Moments of the LogSV volatility and the expected quadratic variance:
!> closed-form truncation solution of Proposition 3.3 of Sepp and Rakhmonov (2024),
!> Eqs. (3.48)-(3.54), and the variance-swap backbone bootstrap.
!>
!> Translates stochvolmodels/models/logsv/moments.py and fitters/logsv_backbone.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_moments
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: mat_inv, expm, eye
   use svm_logsv_params, only: logsv_params_t
   implicit none
   private

   public :: get_vol_moments_lambda, compute_analytic_vol_moments, compute_analytic_qvar
   public :: compute_vol_moments_t, compute_expected_vol_t, compute_sqrt_qvar_t
   public :: print_vol_moments_stability, fit_model_vol_backbone_to_varswaps

contains

   !> truncated moment generator Lambda^(1,k*) of Eq. (3.48)
   function get_vol_moments_lambda(params, n_terms) result(lam)
      type(logsv_params_t), intent(in) :: params
      integer, intent(in), optional :: n_terms
      real(dp), allocatable :: lam(:, :)
      integer :: nt, i, n
      real(dp) :: kappa2, kappa, cn
      nt = 4
      if (present(n_terms)) nt = n_terms
      kappa2 = params%kappa2
      kappa = params%kappa()
      allocate (lam(nt, nt))
      lam = 0.0_dp
      lam(1, 1) = -kappa
      lam(1, 2) = -kappa2
      lam(2, 1) = 2.0_dp*c(2)*params%theta
      lam(2, 2) = c(2) - 2.0_dp*kappa
      if (nt > 2) lam(2, 3) = -2.0_dp*kappa2
      do i = 3, nt
         n = i
         cn = c(n)
         lam(i, i - 2) = cn*params%theta2()
         lam(i, i - 1) = 2.0_dp*cn*params%theta
         lam(i, i) = cn - n*kappa
         if (i + 1 <= nt) lam(i, i + 1) = -n*kappa2
      end do
   contains
      pure real(dp) function c(nn)
         integer, intent(in) :: nn
         c = 0.5_dp*params%vartheta2()*nn*(nn - 1.0_dp)
      end function c
   end function get_vol_moments_lambda

   !> moments E[Y_t^n], n = 1..k*, of Y = sigma - theta by Eq. (3.49), or with is_qvar
   !> their integrals over [0, t] by Eq. (3.54)
   function compute_analytic_vol_moments(params, t, n_terms, is_qvar) result(sol)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: t
      integer, intent(in), optional :: n_terms
      logical, intent(in), optional :: is_qvar
      real(dp), allocatable :: sol(:)
      real(dp), allocatable :: lam(:, :), i_m(:, :), e_m(:, :), m_rhs(:, :), y0(:), rhs(:)
      integer :: nt, n
      logical :: qvar
      real(dp) :: y
      nt = 4; qvar = .false.
      if (present(n_terms)) nt = n_terms
      if (present(is_qvar)) qvar = is_qvar
      lam = get_vol_moments_lambda(params, nt)
      y = params%sigma0 - params%theta
      allocate (y0(nt), rhs(nt))
      do n = 1, nt
         y0(n) = y**n
      end do
      if (abs(t) <= 1e-8_dp) then   ! np.isclose(|t|, 0)
         sol = y0
         return
      end if
      rhs = 0.0_dp
      rhs(2) = params%vartheta2()*params%theta2()
      rhs(nt) = -nt*params%kappa2*y**(nt + 1)   ! closure of Eq. (3.51)
      i_m = mat_inv(lam)
      e_m = expm(lam*t)
      m_rhs = matmul(i_m, e_m - eye(nt))
      if (qvar) then
         sol = matmul(m_rhs, y0) + matmul(matmul(i_m, m_rhs - t*eye(nt)), rhs)
      else
         sol = matmul(e_m, y0) + matmul(m_rhs, rhs)
      end if
   end function compute_analytic_vol_moments

   !> annualized expected quadratic variance, Eq. (3.53)
   real(dp) function compute_analytic_qvar(params, ttm, n_terms) result(qvar)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm
      integer, intent(in), optional :: n_terms
      real(dp), allocatable :: m(:)
      if (abs(ttm) <= 1e-8_dp) then
         qvar = params%sigma0**2
      else
         m = compute_analytic_vol_moments(params, ttm, n_terms, is_qvar=.true.)
         qvar = (m(2) + 2.0_dp*params%theta*m(1))/ttm + params%theta2()
      end if
   end function compute_analytic_qvar

   function compute_vol_moments_t(params, ttm, n_terms) result(moments)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm(:)
      integer, intent(in), optional :: n_terms
      real(dp), allocatable :: moments(:, :)
      integer :: nt, i
      nt = 4
      if (present(n_terms)) nt = n_terms
      allocate (moments(size(ttm), nt))
      do i = 1, size(ttm)
         moments(i, :) = compute_analytic_vol_moments(params, ttm(i), nt)
      end do
   end function compute_vol_moments_t

   !> E[sigma_t] = E[Y_t] + theta
   function compute_expected_vol_t(params, t, n_terms) result(ev)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: t(:)
      integer, intent(in), optional :: n_terms
      real(dp) :: ev(size(t))
      real(dp), allocatable :: m(:)
      integer :: i
      do i = 1, size(t)
         m = compute_analytic_vol_moments(params, t(i), n_terms)
         ev(i) = m(1) + params%theta
      end do
   end function compute_expected_vol_t

   !> model variance-swap volatility sqrt(E[I_t]/t)
   function compute_sqrt_qvar_t(params, t, n_terms) result(ev)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: t(:)
      integer, intent(in), optional :: n_terms
      real(dp) :: ev(size(t))
      integer :: i
      do i = 1, size(t)
         ev(i) = sqrt(compute_analytic_qvar(params, t(i), n_terms))
      end do
   end function compute_sqrt_qvar_t

   !> print the diagonal stability conditions c(n) - n kappa < 0, n = 2, 3, 4
   subroutine print_vol_moments_stability(params, unit)
      type(logsv_params_t), intent(in) :: params
      integer, intent(in), optional :: unit
      integer :: u, n
      real(dp) :: cn
      u = 6
      if (present(unit)) u = unit
      do n = 2, 4
         cn = 0.5_dp*params%vartheta2()*n*(n - 1.0_dp)
         write (u, '(a,i0,a,es14.6,a,l1)') 'cond', n, ' = c(n) - n kappa = ', cn - n*params%kappa(), &
            ', moment finite: ', cn - n*params%kappa() < 0.0_dp
      end do
   end subroutine print_vol_moments_stability

   !> bootstrap piecewise-constant loadings eta_i so the model matches variance-swap
   !> quotes K_i at maturities T_i: eta_i = sqrt((A_i - A_{i-1})/(B_i - B_{i-1})) with
   !> A_i = T_i K_i^2 and B_i the model integrated variance (fitters/logsv_backbone.py)
   function fit_model_vol_backbone_to_varswaps(params, ttms, varswap_vols, n_terms, verbose) result(etas)
      type(logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttms(:), varswap_vols(:)
      integer, intent(in), optional :: n_terms
      logical, intent(in), optional :: verbose
      real(dp) :: etas(size(ttms))
      real(dp) :: market_total(size(ttms)), model_total(size(ttms)), dm(size(ttms)), dmod(size(ttms))
      type(logsv_params_t) :: base
      integer :: i, n
      n = size(ttms)
      if (n == 0 .or. any(ttms <= 0.0_dp)) error stop 'variance-swap maturities must be positive'
      if (n > 1) then
         if (any(ttms(2:) - ttms(:n - 1) <= 0.0_dp)) error stop 'variance-swap maturities must increase'
      end if
      if (any(varswap_vols <= 0.0_dp) .or. .not. all(is_finite(varswap_vols))) &
         error stop 'variance-swap quotes must be finite positive volatilities'
      base = params
      market_total = ttms*varswap_vols**2
      do i = 1, n
         model_total(i) = ttms(i)*compute_analytic_qvar(base, ttms(i), n_terms)
      end do
      dm = market_total - [0.0_dp, market_total(:n - 1)]
      dmod = model_total - [0.0_dp, model_total(:n - 1)]
      if (any(dm <= 0.0_dp)) error stop 'market integrated variance must have finite positive increments'
      if (any(dmod <= 0.0_dp) .or. .not. all(is_finite(dmod))) &
         error stop 'model integrated variance must have finite positive increments'
      etas = sqrt(dm/dmod)
      if (present(verbose)) then
         if (verbose) then
            write (*, '(a)') '       ttm   varswap_vol  market_total   model_total     model_eta'
            do i = 1, n
               write (*, '(5f14.6)') ttms(i), varswap_vols(i), market_total(i), model_total(i), etas(i)
            end do
         end if
      end if
   end function fit_model_vol_backbone_to_varswaps

end module svm_logsv_moments
