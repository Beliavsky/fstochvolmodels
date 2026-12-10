!> Factor HJM yield-curve bases and the parameters of the factor HJM model with a log-normal
!> stochastic volatility driver (pricers/factor_hjm/rate_factor_basis.py and
!> rate_logsv_params.py; Sepp and Rakhmonov (2025), Review of Derivatives Research 28:12):
!>
!> * the single-factor Cheyette basis of Eq. (17), the Nelson-Siegel basis of Sec. 2.3 and the
!>   piecewise-exponential CheyettePEND basis: integrated bond coefficients of Eq. (16),
!>   generating matrices, the auxiliary drift Omega of Eq. (5), bonds, annuities, swap rates
!>   with state gradients and Libor rates over simulated states;
!> * piecewise-constant term structures;
!> * single- and multi-factor parameters with the deterministic annuity-measure state means of
!>   Eq. (37), the annuity-measure transform of Theorem 3.1 and the T-forward transform.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_factor_hjm
   use svm_kinds, only: dp
   use svm_utils, only: mat_inv
   use svm_ode, only: ode_system_t, solve_rk45
   use svm_rate_core, only: rate_bracket, pw_const, pw_const_row, default_swap_term_structure, df_fast, rate_g, &
                            generate_ttms_grid
   implicit none
   private

   integer, parameter, public :: BASIS_CHEYETTE1D = 1, BASIS_NELSON_SIEGEL = 2, BASIS_CHEYETTE_PEND = 3

   !> yield-curve basis of the factor HJM decomposition, Eq. (2)
   type, public :: hjm_basis_t
      integer :: kind = BASIS_NELSON_SIEGEL
      real(dp) :: meanrev = 0.0_dp, mrv0 = 0.0_dp, mrv_delta = 0.0_dp
      real(dp), allocatable :: key_terms(:)
   contains
      procedure :: nb_factors => b_nb_factors
      procedure :: nb_aux_factors => b_nb_aux_factors
      procedure :: calc_mrvs => b_calc_mrvs
      procedure :: calc_mrvs_extra => b_calc_mrvs_extra
      procedure :: get_basis => b_get_basis
      procedure :: get_aux_basis => b_get_aux_basis
      procedure :: generating_matrix => b_generating_matrix
      procedure :: aux_generating_matrix => b_aux_generating_matrix
      procedure :: matrix_b => b_matrix_b
      procedure :: calc_omega => b_calc_omega
      procedure :: bond_coeffs => b_bond_coeffs
      procedure :: bond => b_bond
      procedure :: bond_grad => b_bond_grad
      procedure :: annuity => b_annuity
      procedure :: annuity_grad => b_annuity_grad
      procedure :: swap_rate => b_swap_rate
      procedure :: libor_rate => b_libor_rate
      procedure :: calculate_swap_rate => b_calculate_swap_rate
   end type hjm_basis_t

   !> piecewise-constant term structure: xs(i, :) holds on (ts(i), ts(i+1)]
   type, public :: term_structure_t
      real(dp), allocatable :: ts(:), xs(:, :)
      logical :: flat_extrapol = .false.
   contains
      procedure :: pw_const => ts_pw_const
      procedure :: value => ts_value
      procedure :: interpolate => ts_interpolate
   end type term_structure_t

   !> RateLogSvParams: single-factor Cheyette parameters
   type, public :: rate_logsv_params_t
      real(dp) :: sigma0 = 1.0_dp, theta = 1.0_dp, kappa1 = 0.0_dp, kappa2 = 0.0_dp
      type(term_structure_t) :: alpha, b, beta, volvol
      character(len=8) :: ccy = 'USD'
      type(hjm_basis_t) :: basis
      real(dp) :: term = 1.0_dp
      real(dp) :: q = 0.0_dp
      logical :: has_q = .false.
   contains
      procedure :: calc_mean_states => sp_calc_mean_states
      procedure :: transform_qa_params => sp_transform_qa
      procedure :: transform_qt_params => sp_transform_qt
      procedure :: reduce => sp_reduce
   end type rate_logsv_params_t

   !> MultiFactRateLogSvParams
   type, public :: mf_rate_logsv_params_t
      real(dp) :: sigma0 = 1.0_dp, theta = 1.0_dp, kappa1 = 0.0_dp, kappa2 = 0.0_dp
      type(term_structure_t) :: beta, volvol
      real(dp), allocatable :: a(:, :), r(:, :)
      type(hjm_basis_t) :: basis
      character(len=8) :: ccy = 'USD'
      character(len=8) :: vol_interpolation = 'BY_YIELD'
      real(dp) :: q = 0.0_dp
      logical :: has_q = .false.
      !> derived: factor vols C(t), covariances M(t) and auxiliary drifts Omega(t)
      real(dp), allocatable :: c(:, :, :), m(:, :, :), omega(:, :), ts(:), key_terms(:)
   contains
      procedure :: init => mf_init
      procedure :: calc_factor_vols => mf_calc_factor_vols
      procedure :: calc_factor_vols_dln => mf_calc_factor_vols_dln
      procedure :: calc_qa_mean_states => mf_calc_qa_mean_states
      procedure :: transform_qa_params => mf_transform_qa
      procedure :: transform_qt_params => mf_transform_qt
      procedure :: check_qt_kappa2 => mf_check_qt_kappa2
      procedure :: check_qa_kappa2 => mf_check_qa_kappa2
      procedure :: reduce => mf_reduce
      procedure :: update_params => mf_update_params
      procedure :: q_value => mf_q_value
   end type mf_rate_logsv_params_t

   !> Eq. (37) state-mean ODE of the single-factor model
   type, extends(ode_system_t) :: sp_mean_ode_t
      type(rate_logsv_params_t) :: p
      real(dp), allocatable :: ts_sw(:)
   contains
      procedure :: rhs => sp_mean_rhs
   end type sp_mean_ode_t

   !> Eq. (37) state-mean ODE of the multi-factor model
   type, extends(ode_system_t) :: mf_mean_ode_t
      type(mf_rate_logsv_params_t) :: p
      real(dp), allocatable :: ts_sw(:)
   contains
      procedure :: rhs => mf_mean_rhs
   end type mf_mean_ode_t

   public :: cheyette1d, nelson_siegel, cheyette_pend, term_structure_from_scalar, term_structure_from_vec
   public :: new_mf_rate_logsv_params, get_frac, cholesky_lower

contains

   ! ---------------------------------------------------------------- bases

   type(hjm_basis_t) function cheyette1d(meanrev) result(b)
      real(dp), intent(in) :: meanrev
      if (.not. meanrev > 0.0_dp) error stop 'Cheyette1D: meanrev must be positive'
      b%kind = BASIS_CHEYETTE1D
      b%meanrev = meanrev
      allocate (b%key_terms(0))
   end function cheyette1d

   type(hjm_basis_t) function nelson_siegel(meanrev, key_terms) result(b)
      real(dp), intent(in) :: meanrev, key_terms(:)
      if (.not. meanrev > 0.0_dp) error stop 'NelsonSiegel: meanrev must be positive'
      if (size(key_terms) /= 3) error stop 'NelsonSiegel: three key terms required'
      b%kind = BASIS_NELSON_SIEGEL
      b%meanrev = meanrev
      b%key_terms = key_terms
   end function nelson_siegel

   type(hjm_basis_t) function cheyette_pend(mrv0, mrv_delta, key_terms) result(b)
      real(dp), intent(in) :: mrv0, mrv_delta, key_terms(:)
      if (.not. (mrv0 > 0.0_dp .and. mrv_delta > 0.0_dp)) error stop 'CheyettePEND: positive mean reversions required'
      if (size(key_terms) /= 3) error stop 'CheyettePEND: three key terms required'
      b%kind = BASIS_CHEYETTE_PEND
      b%mrv0 = mrv0
      b%mrv_delta = mrv_delta
      b%key_terms = key_terms
   end function cheyette_pend

   pure integer function b_nb_factors(self) result(n)
      class(hjm_basis_t), intent(in) :: self
      n = merge(1, 3, self%kind == BASIS_CHEYETTE1D)
   end function b_nb_factors

   pure integer function b_nb_aux_factors(self) result(n)
      class(hjm_basis_t), intent(in) :: self
      select case (self%kind)
      case (BASIS_CHEYETTE1D)
         n = 1
      case (BASIS_NELSON_SIEGEL)
         n = 8
      case default
         n = 3 + 2*3 - 1
      end select
   end function b_nb_aux_factors

   !> np.arange(start, stop, step): start + i step for i < ceil((stop - start)/step)
   pure function np_arange(start, stop, step) result(v)
      real(dp), intent(in) :: start, stop, step
      real(dp), allocatable :: v(:)
      integer :: n, i
      n = max(0, ceiling((stop - start)/step))
      v = [(start + real(i, dp)*step, i = 0, n - 1)]
   end function np_arange

   function b_calc_mrvs(self) result(v)
      class(hjm_basis_t), intent(in) :: self
      real(dp), allocatable :: v(:)
      v = np_arange(self%mrv0, self%mrv0 + self%mrv_delta*self%nb_factors() - 1e-6_dp, self%mrv_delta)
   end function b_calc_mrvs

   function b_calc_mrvs_extra(self) result(v)
      class(hjm_basis_t), intent(in) :: self
      real(dp), allocatable :: v(:)
      v = np_arange(2.0_dp*self%mrv0, 2.0_dp*self%mrv0 + self%mrv_delta*(2.0_dp*self%nb_factors() - 2.0_dp) + 1e-6_dp, &
                    self%mrv_delta)
   end function b_calc_mrvs_extra

   !> main basis B(tau) of Eq. (2)
   function b_get_basis(self, tau) result(v)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: tau
      real(dp), allocatable :: v(:)
      real(dp) :: e
      select case (self%kind)
      case (BASIS_NELSON_SIEGEL)
         e = exp(-self%meanrev*tau)
         v = [1.0_dp, e, tau*e]
      case (BASIS_CHEYETTE_PEND)
         v = exp(-self%calc_mrvs()*tau)
      case default
         error stop 'not supported for Cheyette1D'
      end select
   end function b_get_basis

   !> auxiliary basis B~(tau) of Eq. (2)
   function b_get_aux_basis(self, tau) result(v)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: tau
      real(dp), allocatable :: v(:)
      real(dp) :: e, e2
      select case (self%kind)
      case (BASIS_NELSON_SIEGEL)
         e = exp(-self%meanrev*tau)
         e2 = exp(-2.0_dp*self%meanrev*tau)
         v = [1.0_dp, tau, e, tau*e, 0.5_dp*tau*tau*e, e2, tau*e2, 0.5_dp*tau*tau*e2]
      case (BASIS_CHEYETTE_PEND)
         v = [exp(-self%calc_mrvs()*tau), exp(-self%calc_mrvs_extra()*tau)]
      case default
         error stop 'not supported for Cheyette1D'
      end select
   end function b_get_aux_basis

   !> generator D of the main basis, B(tau) = B_0 exp(D tau), Eq. (3)
   function b_generating_matrix(self) result(d)
      class(hjm_basis_t), intent(in) :: self
      real(dp), allocatable :: d(:, :)
      real(dp), allocatable :: mr(:)
      integer :: i
      allocate (d(self%nb_factors(), self%nb_factors()))
      d = 0.0_dp
      select case (self%kind)
      case (BASIS_NELSON_SIEGEL)
         d(2, 2) = -self%meanrev
         d(3, 3) = -self%meanrev
         d(2, 3) = 1.0_dp
      case (BASIS_CHEYETTE_PEND)
         mr = self%calc_mrvs()
         do i = 1, size(mr)
            d(i, i) = -mr(i)
         end do
      case default
         error stop 'not supported for Cheyette1D'
      end select
   end function b_generating_matrix

   !> generator D~ of the auxiliary basis (spectrum of Eq. (24))
   function b_aux_generating_matrix(self) result(d)
      class(hjm_basis_t), intent(in) :: self
      real(dp), allocatable :: d(:, :)
      real(dp), allocatable :: mr(:)
      integer :: i
      allocate (d(self%nb_aux_factors(), self%nb_aux_factors()))
      d = 0.0_dp
      select case (self%kind)
      case (BASIS_NELSON_SIEGEL)
         d(1, 2) = 1.0_dp
         d(3, 3) = -self%meanrev; d(4, 4) = -self%meanrev; d(5, 5) = -self%meanrev
         d(3, 4) = 1.0_dp; d(4, 5) = 1.0_dp
         d(6, 6) = -2.0_dp*self%meanrev; d(7, 7) = -2.0_dp*self%meanrev; d(8, 8) = -2.0_dp*self%meanrev
         d(6, 7) = 1.0_dp; d(7, 8) = 1.0_dp
      case (BASIS_CHEYETTE_PEND)
         mr = [self%calc_mrvs(), self%calc_mrvs_extra()]
         do i = 1, size(mr)
            d(i, i) = -mr(i)
         end do
      case default
         error stop 'not supported for Cheyette1D'
      end select
   end function b_aux_generating_matrix

   !> basis values at the key tenors, row i = B_P(tau_i)/tau_i
   function b_matrix_b(self) result(bm)
      class(hjm_basis_t), intent(in) :: self
      real(dp), allocatable :: bm(:, :), bpx(:), bpy(:)
      integer :: i
      if (self%kind == BASIS_CHEYETTE1D) error stop 'not supported for Cheyette1D'
      allocate (bm(size(self%key_terms), self%nb_factors()))
      do i = 1, size(self%key_terms)
         call self%bond_coeffs(self%key_terms(i), bpx, bpy)
         bm(i, :) = 1.0_dp/self%key_terms(i)*bpx
      end do
   end function b_matrix_b

   !> auxiliary drift Omega of Eq. (5) for the factor covariance m
   function b_calc_omega(self, m) result(om)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: m(:, :)
      real(dp), allocatable :: om(:), mr(:), mre(:)
      real(dp) :: mrv, mrv2, s
      integer :: i, j, k, nf
      nf = self%nb_factors()
      if (size(m, 1) /= nf .or. size(m, 2) /= nf) error stop 'calc_Omega: covariance shape'
      allocate (om(self%nb_aux_factors()))
      om = 0.0_dp
      select case (self%kind)
      case (BASIS_NELSON_SIEGEL)
         mrv = self%meanrev
         mrv2 = mrv*mrv
         om(1) = m(1, 2)/mrv + m(1, 3)/mrv2
         om(2) = m(1, 1)
         om(3) = -m(1, 2)/mrv - m(1, 3)/mrv2 + m(2, 2)/mrv + m(2, 3)/mrv2
         om(4) = m(1, 2) - m(1, 3)/mrv + m(2, 3)/mrv + m(3, 3)/mrv2
         om(5) = 2.0_dp*m(1, 3)
         om(6) = -m(2, 2)/mrv - m(2, 3)/mrv2
         om(7) = -2.0_dp/mrv*m(2, 3) - 1.0_dp/mrv2*m(3, 3)
         om(8) = -2.0_dp/mrv*m(3, 3)
      case (BASIS_CHEYETTE_PEND)
         mr = self%calc_mrvs()
         mre = self%calc_mrvs_extra()
         do i = 1, size(mr)
            om(i) = dot_product(m(i, :), 1.0_dp/mr)
         end do
         do k = 0, size(mre) - 1
            s = 0.0_dp
            do j = 0, k
               i = k - j
               if (i < nf .and. j < nf) s = s - m(i + 1, j + 1)/mr(j + 1)
            end do
            om(size(mr) + k + 1) = s
         end do
      case default
         error stop 'not supported for Cheyette1D'
      end select
   end function b_calc_omega

   !> integrated basis coefficients B_P(tau) and B~_P(tau) of Eq. (16)
   subroutine b_bond_coeffs(self, tau, bpx, bpy)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: tau
      real(dp), allocatable, intent(out) :: bpx(:), bpy(:)
      real(dp) :: mrv, mrv2, mrv3, mt, mt2, e, e2, g
      real(dp), allocatable :: mr(:), mre(:)
      select case (self%kind)
      case (BASIS_CHEYETTE1D)
         g = (1.0_dp - exp(-self%meanrev*tau))/self%meanrev
         bpx = [g]
         bpy = [0.5_dp*g*g]
      case (BASIS_NELSON_SIEGEL)
         mrv = self%meanrev
         mrv2 = mrv*mrv
         mrv3 = mrv*mrv*mrv
         mt = mrv*tau
         mt2 = mt*mt
         e = exp(-mt)
         e2 = exp(-2.0_dp*mt)
         bpx = [tau, (1.0_dp - e)/mrv, (1.0_dp - e*(1.0_dp + mt))/mrv2]
         bpy = [tau, 0.5_dp*tau*tau, (1.0_dp - e)/mrv, (1.0_dp - e*(1.0_dp + mt))/mrv2, &
                (1.0_dp - e*(1.0_dp + mt + 0.5_dp*mt2))/mrv3, 0.5_dp*(1.0_dp - e2)/mrv, &
                0.25_dp*(1.0_dp - e2*(1 + 2.0_dp*mt))/mrv2, 0.125_dp*(1.0_dp - e2*(1.0_dp + 2.0_dp*mt + 2.0_dp*mt2))/mrv3]
      case default
         mr = self%calc_mrvs()
         mre = self%calc_mrvs_extra()
         bpx = (1.0_dp - exp(-mr*tau))/mr
         bpy = [(1.0_dp - exp(-mr*tau))/mr, (1.0_dp - exp(-mre*tau))/mre]
      end select
   end subroutine b_bond_coeffs

   !> zero-coupon bonds of Eq. (15) over states x(paths, d), y(paths, m)
   function b_bond(self, t, tt, x, y, ccy) result(bv)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, tt, x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp) :: bv(size(x, 1))
      real(dp), allocatable :: bpx(:), bpy(:)
      integer :: i
      if (t > tt) error stop 'bond: t <= T required'
      if (size(x, 2) /= self%nb_factors() .or. size(y, 2) /= self%nb_aux_factors() .or. size(x, 1) /= size(y, 1)) &
         error stop 'bond: state shapes'
      call self%bond_coeffs(tt - t, bpx, bpy)
      do i = 1, size(x, 1)
         bv(i) = df_fast(tt, ccy)/df_fast(t, ccy)*exp(-dot_product(bpx, x(i, :)) - dot_product(bpy, y(i, :)))
      end do
   end function b_bond

   !> state gradients dB/dx_j = -B_PX(j) B
   function b_bond_grad(self, t, tt, x, y, ccy) result(g)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, tt, x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp) :: g(size(x, 1), size(x, 2)), bv(size(x, 1))
      real(dp), allocatable :: bpx(:), bpy(:)
      integer :: j
      call self%bond_coeffs(tt - t, bpx, bpy)
      bv = self%bond(t, tt, x, y, ccy)
      do j = 1, size(x, 2)
         g(:, j) = bv*(-bpx(j))
      end do
   end function b_bond_grad

   function b_annuity(self, t, ts_sw, x, y, ccy) result(a)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, ts_sw(:), x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp) :: a(size(x, 1))
      integer :: i
      a = 0.0_dp
      do i = 2, size(ts_sw)
         a = a + (ts_sw(i) - ts_sw(i - 1))*self%bond(t, ts_sw(i), x, y, ccy)
      end do
   end function b_annuity

   function b_annuity_grad(self, t, ts_sw, x, y, ccy) result(a)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, ts_sw(:), x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp) :: a(size(x, 1), size(x, 2))
      integer :: i
      a = 0.0_dp
      do i = 2, size(ts_sw)
         a = a + (ts_sw(i) - ts_sw(i - 1))*self%bond_grad(t, ts_sw(i), x, y, ccy)
      end do
   end function b_annuity_grad

   !> par swap rate of Eq. (28) and its state gradient
   subroutine b_swap_rate(self, t, ts_sw, x, y, ccy, v0, v1)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, ts_sw(:), x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp), intent(out) :: v0(size(x, 1))
      real(dp), intent(out), optional :: v1(size(x, 1), size(x, 2))
      real(dp) :: d0(size(x, 1)), d1(size(x, 1), size(x, 2)), n0(size(x, 1)), n1(size(x, 1), size(x, 2))
      integer :: i, j, n
      n = size(ts_sw)
      d0 = 0.0_dp
      d1 = 0.0_dp
      do i = 2, n
         d0 = d0 + (ts_sw(i) - ts_sw(i - 1))*self%bond(t, ts_sw(i), x, y, ccy)
         d1 = d1 + (ts_sw(i) - ts_sw(i - 1))*self%bond_grad(t, ts_sw(i), x, y, ccy)
      end do
      n0 = self%bond(t, ts_sw(1), x, y, ccy) - self%bond(t, ts_sw(n), x, y, ccy)
      n1 = self%bond_grad(t, ts_sw(1), x, y, ccy) - self%bond_grad(t, ts_sw(n), x, y, ccy)
      v0 = n0/d0
      if (present(v1)) then
         do j = 1, size(x, 2)
            v1(:, j) = n1(:, j)/d0 - (n0*d1(:, j))/d0**2
         end do
      end if
   end subroutine b_swap_rate

   function b_libor_rate(self, t, t_start, t_end, x, y, ccy) result(l)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: t, t_start, t_end, x(:, :), y(:, :)
      character(len=*), intent(in) :: ccy
      real(dp) :: l(size(x, 1))
      l = 1.0_dp/(t_end - t_start)*(self%bond(t, t_start, x, y, ccy)/self%bond(t, t_end, x, y, ccy) - 1.0_dp)
   end function b_libor_rate

   !> swap rates, annuities and money-market numeraires over simulated states
   subroutine b_calculate_swap_rate(self, ttm, x0, y0, i0, ts_sw, ccy, s_mc, ann_mc, numer)
      class(hjm_basis_t), intent(in) :: self
      real(dp), intent(in) :: ttm, x0(:, :), y0(:, :), i0(:), ts_sw(:)
      character(len=*), intent(in) :: ccy
      real(dp), intent(out) :: s_mc(:), ann_mc(:), numer(:)
      real(dp) :: b0(1), s(size(x0, 1))
      integer :: i
      if (size(s_mc) /= size(x0, 1) .or. size(ann_mc) /= size(x0, 1) .or. size(numer) /= size(x0, 1) .or. &
          size(i0) /= size(x0, 1)) error stop 'calculate_swap_rate: one value per path required'
      call self%swap_rate(ttm, ts_sw, x0, y0, ccy, s)
      s_mc = s
      ann_mc = self%annuity(ttm, ts_sw, x0, y0, ccy)
      b0 = self%bond(0.0_dp, ttm, zeros(1, size(x0, 2)), zeros(1, size(y0, 2)), ccy)
      do i = 1, size(i0)
         numer(i) = 1.0_dp/b0(1)*exp(i0(i))
      end do
   end subroutine b_calculate_swap_rate

   pure function zeros(n, m) result(z)
      integer, intent(in) :: n, m
      real(dp) :: z(n, m)
      z = 0.0_dp
   end function zeros

   ! ---------------------------------------------------------------- term structures

   type(term_structure_t) function term_structure_from_scalar(ts, x, flat_extrapol) result(s)
      real(dp), intent(in) :: ts(:), x
      logical, intent(in), optional :: flat_extrapol
      allocate (s%xs(size(ts) - 1, 1))
      s%ts = ts
      s%xs = x
      if (present(flat_extrapol)) s%flat_extrapol = flat_extrapol
   end function term_structure_from_scalar

   type(term_structure_t) function term_structure_from_vec(ts, x, flat_extrapol) result(s)
      real(dp), intent(in) :: ts(:), x(:)
      logical, intent(in), optional :: flat_extrapol
      integer :: j
      allocate (s%xs(size(ts) - 1, size(x)))
      s%ts = ts
      do j = 1, size(x)
         s%xs(:, j) = x(j)
      end do
      if (present(flat_extrapol)) s%flat_extrapol = flat_extrapol
   end function term_structure_from_vec

   function ts_pw_const(self, t) result(v)
      class(term_structure_t), intent(in) :: self
      real(dp), intent(in) :: t
      real(dp) :: v(size(self%xs, 2))
      v = pw_const_row(self%ts, self%xs, t, self%flat_extrapol, 1)
   end function ts_pw_const

   !> scalar value of a one-column term structure
   real(dp) function ts_value(self, t) result(v)
      class(term_structure_t), intent(in) :: self
      real(dp), intent(in) :: t
      v = pw_const(self%ts, self%xs(:, 1), t, self%flat_extrapol, 1)
   end function ts_value

   function ts_interpolate(self, times) result(v)
      class(term_structure_t), intent(in) :: self
      real(dp), intent(in) :: times(:)
      real(dp) :: v(size(times), size(self%xs, 2))
      integer :: i
      do i = 1, size(times)
         v(i, :) = self%pw_const(times(i))
      end do
   end function ts_interpolate

   ! ---------------------------------------------------------------- single-factor parameters

   subroutine sp_mean_rhs(self, t, y, dydt)
      class(sp_mean_ode_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      real(dp) :: x(1, 1), yy(1, 1), sigma, a_t, beta_t, a0(1), a1(1, 1), loga_der, kr
      x(1, 1) = real(y(1), dp); yy(1, 1) = real(y(2), dp); sigma = real(y(3), dp)
      kr = self%p%basis%meanrev
      a_t = self%p%alpha%value(t)
      beta_t = self%p%beta%value(t)
      a0 = self%p%basis%annuity(t, self%ts_sw, x, yy, trim(self%p%ccy))
      a1 = self%p%basis%annuity_grad(t, self%ts_sw, x, yy, trim(self%p%ccy))
      loga_der = 1.0_dp/a0(1)*a1(1, 1)
      dydt(1) = yy(1, 1) - kr*x(1, 1) + loga_der*a_t**2*sigma**2
      dydt(2) = a_t**2*sigma**2 - 2.0_dp*kr*yy(1, 1)
      dydt(3) = (self%p%kappa1 + self%p%kappa2*sigma)*(self%p%theta - sigma) + a_t*beta_t*loga_der*sigma**2
   end subroutine sp_mean_rhs

   !> deterministic annuity-measure state means of Eq. (37) at t_grid (single factor)
   subroutine sp_calc_mean_states(self, expiry, t_grid, mx, my)
      class(rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: expiry, t_grid(:)
      real(dp), allocatable, intent(out) :: mx(:), my(:)
      type(sp_mean_ode_t) :: ode
      complex(dp) :: y(3)
      complex(dp), allocatable :: ye(:, :)
      logical :: ok
      ode%p = self
      ode%ts_sw = default_swap_term_structure(expiry, self%term)
      y = [(0.0_dp, 0.0_dp), (0.0_dp, 0.0_dp), cmplx(self%sigma0, 0.0_dp, dp)]
      call solve_rk45(ode, 0.0_dp, expiry, y, ok, t_eval=t_grid, y_eval=ye)
      mx = real(ye(1, :), dp)
      my = real(ye(2, :), dp)
   end subroutine sp_calc_mean_states

   integer function grid_index(t_grid, expiry) result(k)
      real(dp), intent(in) :: t_grid(:), expiry
      integer :: i
      k = 0
      do i = 1, size(t_grid)
         if (t_grid(i) == expiry) then
            k = i
            return
         end if
      end do
      error stop 'expiry must be in grid'
   end function grid_index

   !> annuity-measure parameters of Theorem 3.1 (single factor): a, term0..2, beta, volvol
   subroutine sp_transform_qa(self, expiry, tenor, t_grid, a, term0, term1, term2, beta_i, volvol_i, ts_sw)
      class(rate_logsv_params_t), intent(inout) :: self
      real(dp), intent(in) :: expiry, tenor, t_grid(:)
      real(dp), allocatable, intent(out) :: a(:), term0(:), term1(:), term2(:), beta_i(:), volvol_i(:), ts_sw(:)
      real(dp), allocatable :: g(:), mx(:), my(:), sd1(:), ann(:), ann1(:), loga(:), al(:), beta2(:)
      real(dp) :: q, x(1, 1), yy(1, 1), v0(1), v1(1, 1), an(1), ag(1, 1), th, k1, k2
      integer :: k, i
      if (.not. self%has_q) then
         self%q = self%theta
         self%has_q = .true.
      end if
      q = self%q; th = self%theta; k1 = self%kappa1; k2 = self%kappa2
      if (tenor /= self%term) error stop 'transform_QA_params: tenor must equal the key tenor'
      ts_sw = default_swap_term_structure(expiry, tenor)
      k = grid_index(t_grid, expiry)
      g = t_grid(:k)
      call self%calc_mean_states(expiry, g, mx, my)
      allocate (sd1(k), ann(k), ann1(k))
      do i = 1, k
         x(1, 1) = mx(i); yy(1, 1) = my(i)
         call self%basis%swap_rate(g(i), ts_sw, x, yy, trim(self%ccy), v0, v1)
         sd1(i) = v1(1, 1)
         an = self%basis%annuity(g(i), ts_sw, x, yy, trim(self%ccy))
         ag = self%basis%annuity_grad(g(i), ts_sw, x, yy, trim(self%ccy))
         ann(i) = an(1)
         ann1(i) = ag(1, 1)
      end do
      loga = ann1/ann
      block
         real(dp) :: tmp(k, 1)
         tmp = self%alpha%interpolate(g); al = tmp(:, 1)
         tmp = self%beta%interpolate(g); beta_i = tmp(:, 1)
         tmp = self%volvol%interpolate(g); volvol_i = tmp(:, 1)
      end block
      a = al*sd1
      beta2 = beta_i*loga
      term0 = al*beta2*(q**2) + (th - q)*k1 + (th - q)*k2*q
      term1 = k1 - k2*q + 2.0_dp*(k2 - al*beta2)*q - (th - q)*k2
      term2 = k2 - al*beta2
   end subroutine sp_transform_qa

   !> T-forward parameters for options on rate futures (single factor)
   subroutine sp_transform_qt(self, expiry, t_start, t_end, t_grid, a, delta, term0, term1, term2, beta_i, volvol_i)
      class(rate_logsv_params_t), intent(inout) :: self
      real(dp), intent(in) :: expiry, t_start, t_end, t_grid(:)
      real(dp), allocatable, intent(out) :: a(:), delta(:), term0(:), term1(:), term2(:), beta_i(:), volvol_i(:)
      real(dp), allocatable :: al(:), g_t_t(:), eta(:), beta2(:)
      real(dp) :: q, k, g_se, tmp(size(t_grid), 1)
      self%q = self%theta
      self%has_q = .true.
      q = self%q
      tmp = self%alpha%interpolate(t_grid); al = tmp(:, 1)
      tmp = self%beta%interpolate(t_grid); beta_i = tmp(:, 1)
      tmp = self%volvol%interpolate(t_grid); volvol_i = tmp(:, 1)
      k = self%basis%meanrev
      g_t_t = rate_g(k, t_grid, expiry)
      g_se = rate_g(k, t_start, t_end)
      a = al*g_se*exp(-k*(t_start - t_grid))
      eta = al*g_t_t
      beta2 = beta_i*g_t_t
      delta = a*eta
      term0 = al*beta2*(q**2)
      term1 = self%kappa1 - self%kappa2*q + 2.0_dp*(self%kappa2 + al*beta2)*q
      term2 = self%kappa2 + al*beta2
   end subroutine sp_transform_qt

   !> keep the first idx term-structure intervals
   type(rate_logsv_params_t) function sp_reduce(self, idx) result(p)
      class(rate_logsv_params_t), intent(in) :: self
      integer, intent(in) :: idx
      p = self
      p%has_q = .false.
      p%q = 0.0_dp
      p%alpha = cut(self%alpha)
      p%b = cut(self%b)
      p%beta = cut(self%beta)
      p%volvol = cut(self%volvol)
   contains
      type(term_structure_t) function cut(s) result(o)
         type(term_structure_t), intent(in) :: s
         o%ts = s%ts(:idx + 1)
         o%xs = s%xs(:idx, :)
         o%flat_extrapol = .false.
      end function cut
   end function sp_reduce

   ! ---------------------------------------------------------------- multi-factor parameters

   !> lower Cholesky factor (numpy.linalg.cholesky)
   function cholesky_lower(a) result(l)
      real(dp), intent(in) :: a(:, :)
      real(dp) :: l(size(a, 1), size(a, 1))
      real(dp) :: s
      integer :: i, j, n
      n = size(a, 1)
      l = 0.0_dp
      do j = 1, n
         s = a(j, j) - sum(l(j, :j - 1)**2)
         if (s <= 0.0_dp) error stop 'Matrix is not positive definite'
         l(j, j) = sqrt(s)
         do i = j + 1, n
            l(i, j) = (a(i, j) - sum(l(i, :j - 1)*l(j, :j - 1)))/l(j, j)
         end do
      end do
   end function cholesky_lower

   !> MultiFactRateLogSvParams with its derived C, M and Omega
   function new_mf_rate_logsv_params(sigma0, theta, kappa1, kappa2, beta, volvol, a, r, basis, ccy, vol_interpolation, &
                                     q) result(p)
      real(dp), intent(in) :: sigma0, theta, kappa1, kappa2, a(:, :), r(:, :)
      type(term_structure_t), intent(in) :: beta, volvol
      type(hjm_basis_t), intent(in) :: basis
      character(len=*), intent(in), optional :: ccy, vol_interpolation
      real(dp), intent(in), optional :: q
      type(mf_rate_logsv_params_t) :: p
      integer :: i
      p%sigma0 = sigma0; p%theta = theta; p%kappa1 = kappa1; p%kappa2 = kappa2
      p%beta = beta; p%volvol = volvol
      p%basis = basis
      p%r = r
      if (present(ccy)) p%ccy = ccy
      if (present(vol_interpolation)) p%vol_interpolation = vol_interpolation
      if (present(q)) then
         p%q = q
         p%has_q = .true.
      end if
      if (size(a, 1) == 1 .and. size(beta%ts) - 1 /= 1) then
         allocate (p%a(size(beta%ts) - 1, size(a, 2)))
         do i = 1, size(p%a, 1)
            p%a(i, :) = a(1, :)
         end do
      else
         p%a = a
      end if
      call p%init()
   end function new_mf_rate_logsv_params

   !> __post_init__: validate and build C(t) = B^{-1} diag(A) chol(R), M = C C^T, Omega(M)
   subroutine mf_init(self)
      class(mf_rate_logsv_params_t), intent(inout) :: self
      integer :: i, nt, nf
      self%key_terms = self%basis%key_terms
      if (size(self%beta%ts) /= size(self%volvol%ts)) error stop 'beta and volvol must share the time grid'
      if (any(self%beta%ts /= self%volvol%ts)) error stop 'beta and volvol must share the time grid'
      nt = size(self%a, 1)
      nf = self%basis%nb_factors()
      if (nt /= size(self%beta%ts) - 1 .or. size(self%key_terms) /= nf .or. size(self%beta%xs, 2) /= nf .or. &
          size(self%a, 2) /= nf) error stop 'MultiFactRateLogSvParams: inconsistent dimensions'
      if (trim(self%vol_interpolation) /= 'BY_YIELD') error stop 'only BY_YIELD vol interpolation is implemented'
      if (allocated(self%c)) deallocate (self%c, self%m, self%omega)
      allocate (self%c(nt, nf, nf), self%m(nt, nf, nf), self%omega(nt, self%basis%nb_aux_factors()))
      do i = 1, nt
         self%c(i, :, :) = self%calc_factor_vols(self%a(i, :))
         self%m(i, :, :) = matmul(self%c(i, :, :), transpose(self%c(i, :, :)))
         self%omega(i, :) = self%basis%calc_omega(self%m(i, :, :))
      end do
      self%ts = self%beta%ts
   end subroutine mf_init

   real(dp) function mf_q_value(self) result(q)
      class(mf_rate_logsv_params_t), intent(in) :: self
      q = merge(self%q, self%theta, self%has_q)
   end function mf_q_value

   !> deterministic factor volatility matrix C(t) of Eq. (7)
   function mf_calc_factor_vols(self, yield_vols) result(c)
      class(mf_rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: yield_vols(:)
      real(dp), allocatable :: c(:, :), bm(:, :), dg(:, :)
      integer :: i
      if (size(yield_vols) /= self%basis%nb_factors()) error stop 'calc_factor_vols: dimension'
      bm = self%basis%matrix_b()
      allocate (dg(size(yield_vols), size(yield_vols)))
      dg = 0.0_dp
      do i = 1, size(yield_vols)
         dg(i, i) = yield_vols(i)
      end do
      c = matmul(matmul(mat_inv(bm), dg), cholesky_lower(self%r))
   end function mf_calc_factor_vols

   !> displaced log-normal factor vols per path: c(path, :, :)
   function mf_calc_factor_vols_dln(self, yield_vols, yields, b_dln) result(c)
      class(mf_rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: yield_vols(:), yields(:, :), b_dln(:)
      real(dp), allocatable :: c(:, :, :), inv_b(:, :), rc(:, :), dg(:, :)
      integer :: i, j, nf
      nf = self%basis%nb_factors()
      if (size(yield_vols) /= nf .or. size(b_dln) /= nf .or. size(yields, 2) /= nf) error stop 'calc_factor_vols_dln: shapes'
      inv_b = mat_inv(self%basis%matrix_b())
      rc = cholesky_lower(self%r)
      allocate (c(size(yields, 1), nf, nf), dg(nf, nf))
      do i = 1, size(yields, 1)
         dg = 0.0_dp
         do j = 1, nf
            dg(j, j) = yield_vols(j) + yields(i, j)*b_dln(j)
         end do
         c(i, :, :) = matmul(matmul(inv_b, dg), rc)
      end do
   end function mf_calc_factor_vols_dln

   subroutine mf_mean_rhs(self, t, y, dydt)
      class(mf_mean_ode_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      real(dp), allocatable :: x(:, :), yy(:, :), loga(:), beta_t(:), a0(:), a1(:, :)
      real(dp) :: sigma, vol_adj
      integer :: nx, ny, it
      nx = self%p%basis%nb_factors()
      ny = self%p%basis%nb_aux_factors()
      x = reshape(real(y(1:nx), dp), [1, nx])
      yy = reshape(real(y(nx + 1:nx + ny), dp), [1, ny])
      sigma = real(y(nx + ny + 1), dp)
      it = rate_bracket(self%p%ts(2:), t)
      if (it == 0) it = size(self%p%m, 1)
      beta_t = self%p%beta%pw_const(t)
      a0 = self%p%basis%annuity(t, self%ts_sw, x, yy, trim(self%p%ccy))
      a1 = self%p%basis%annuity_grad(t, self%ts_sw, x, yy, trim(self%p%ccy))
      loga = 1.0_dp/a0(1)*a1(1, :)
      dydt(1:nx) = matmul(self%p%basis%generating_matrix(), x(1, :)) + sigma**2*matmul(self%p%m(it, :, :), loga)
      dydt(nx + 1:nx + ny) = matmul(self%p%basis%aux_generating_matrix(), yy(1, :)) + sigma**2*self%p%omega(it, :)
      vol_adj = dot_product(matmul(beta_t, transpose(self%p%c(it, :, :))), loga)
      dydt(nx + ny + 1) = (self%p%kappa1 + self%p%kappa2*sigma)*(self%p%theta - sigma) + sigma**2*vol_adj
   end subroutine mf_mean_rhs

   !> Q^A means of X_t and Y_t at t_grid: mx(time, d), my(time, m)
   subroutine mf_calc_qa_mean_states(self, expiry, tenor, t_grid, x0, y0, mx, my)
      class(mf_rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: expiry, tenor, t_grid(:), x0(:), y0(:)
      real(dp), allocatable, intent(out) :: mx(:, :), my(:, :)
      type(mf_mean_ode_t) :: ode
      complex(dp), allocatable :: y(:), ye(:, :)
      logical :: ok
      integer :: nx, ny
      nx = self%basis%nb_factors()
      ny = self%basis%nb_aux_factors()
      ode%p = self
      ode%ts_sw = default_swap_term_structure(expiry, tenor)
      y = cmplx([x0, y0, self%sigma0], 0.0_dp, dp)
      call solve_rk45(ode, 0.0_dp, expiry, y, ok, t_eval=t_grid, y_eval=ye)
      mx = transpose(real(ye(1:nx, :), dp))
      my = transpose(real(ye(nx + 1:nx + ny, :), dp))
   end subroutine mf_calc_qa_mean_states

   !> a(t), kappa_0..2(t), beta(t), volvol(t) under Q^A (multi-factor transform_QA_params)
   subroutine mf_transform_qa(self, expiry, tenor, t_grid, a, term0, term1, term2, beta_i, volvol_i, ts_sw, x0, y0)
      class(mf_rate_logsv_params_t), intent(inout) :: self
      real(dp), intent(in) :: expiry, tenor, t_grid(:)
      real(dp), allocatable, intent(out) :: a(:, :), term0(:), term1(:), term2(:), beta_i(:, :), volvol_i(:), ts_sw(:)
      real(dp), intent(in), optional :: x0(:), y0(:)
      real(dp), allocatable :: xi(:), yi(:), g(:), mx(:, :), my(:, :), sg(:, :), loga(:, :), beta2(:)
      real(dp) :: v0(1), an(1), th, k1, k2
      real(dp), allocatable :: v1(:, :), ag(:, :)
      integer :: k, i, it, nf
      nf = self%basis%nb_factors()
      if (present(x0)) then
         xi = x0
      else
         allocate (xi(nf)); xi = 0.0_dp
      end if
      if (present(y0)) then
         yi = y0
      else
         allocate (yi(self%basis%nb_aux_factors())); yi = 0.0_dp
      end if
      th = self%theta; k1 = self%kappa1; k2 = self%kappa2
      self%q = self%theta
      self%has_q = .true.
      ts_sw = default_swap_term_structure(expiry, tenor)
      k = grid_index(t_grid, expiry)
      g = t_grid(:k)
      call self%calc_qa_mean_states(expiry, tenor, g, xi, yi, mx, my)
      allocate (sg(k, nf), loga(k, nf), v1(1, nf), ag(1, nf))
      do i = 1, k
         call self%basis%swap_rate(g(i), ts_sw, mx(i:i, :), my(i:i, :), trim(self%ccy), v0, v1)
         sg(i, :) = v1(1, :)
         an = self%basis%annuity(g(i), ts_sw, mx(i:i, :), my(i:i, :), trim(self%ccy))
         ag = self%basis%annuity_grad(g(i), ts_sw, mx(i:i, :), my(i:i, :), trim(self%ccy))
         loga(i, :) = ag(1, :)/an(1)
      end do
      allocate (a(k, nf), beta_i(k, nf), volvol_i(k), beta2(k))
      do i = 1, k
         it = rate_bracket(self%ts(2:), g(i), .true.)
         beta_i(i, :) = self%beta%xs(it, :)
         volvol_i(i) = self%volvol%xs(it, 1)
         a(i, :) = matmul(sg(i, :), self%c(it, :, :))
         beta2(i) = dot_product(beta_i(i, :), matmul(transpose(self%c(it, :, :)), loga(i, :)))
      end do
      term0 = beta2*th*th
      term1 = k1 - k2*th + 2.0_dp*(k2 - beta2)*th
      term2 = k2 - beta2
   end subroutine mf_transform_qa

   !> T-forward parameters for options on rate futures (multi-factor transform_QT_params)
   subroutine mf_transform_qt(self, expiry, t_start, t_end, t_grid, a, eta, term0, term1, term2, beta_i, volvol_i)
      class(mf_rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: expiry, t_start, t_end, t_grid(:)
      real(dp), allocatable, intent(out) :: a(:, :), eta(:, :), term0(:), term1(:), term2(:), beta_i(:, :), volvol_i(:)
      real(dp), allocatable :: g(:), bpe(:), bps(:), bpx(:), bpy(:)
      real(dp) :: q, bxe
      integer :: k, i, it, nf
      if (.not. (expiry <= t_start .and. t_start < t_end)) error stop 'transform_QT_params: expiry <= t_start < t_end'
      q = self%q_value()
      k = grid_index(t_grid, expiry)
      g = t_grid(:k)
      nf = self%basis%nb_factors()
      allocate (a(k, nf), eta(k, nf), beta_i(k, nf), volvol_i(k), term0(k), term1(k), term2(k))
      do i = 1, k
         it = rate_bracket(self%ts(2:), g(i), .true.)
         beta_i(i, :) = self%beta%xs(it, :)
         volvol_i(i) = self%volvol%xs(it, 1)
         call self%basis%bond_coeffs(t_end - g(i), bpe, bpy)
         call self%basis%bond_coeffs(t_start - g(i), bps, bpy)
         call self%basis%bond_coeffs(expiry - g(i), bpx, bpy)
         a(i, :) = matmul(transpose(self%c(it, :, :)), bpe - bps)
         eta(i, :) = matmul(transpose(self%c(it, :, :)), bpx)
         bxe = dot_product(beta_i(i, :), eta(i, :))
         term0(i) = -bxe*q**2
         term1(i) = self%kappa1 - self%kappa2*q + 2.0_dp*(self%kappa2 + bxe)
         term2(i) = self%kappa2 + bxe
      end do
   end subroutine mf_transform_qt

   logical function mf_check_qt_kappa2(self, t_start, t_end) result(ok)
      class(mf_rate_logsv_params_t), intent(in) :: self
      real(dp), intent(in) :: t_start
      real(dp), intent(in), optional :: t_end
      real(dp), allocatable :: a(:, :), eta(:, :), t0(:), t1(:), t2(:), b(:, :), v(:)
      real(dp) :: te
      te = t_start + 0.25_dp
      if (present(t_end)) te = t_end
      call self%transform_qt_params(t_start, t_start, te, generate_ttms_grid([t_start]), a, eta, t0, t1, t2, b, v)
      ok = all(t2 > 0.0_dp)
   end function mf_check_qt_kappa2

   logical function mf_check_qa_kappa2(self, expiry, tenor) result(ok)
      class(mf_rate_logsv_params_t), intent(inout) :: self
      real(dp), intent(in) :: expiry, tenor
      real(dp), allocatable :: a(:, :), t0(:), t1(:), t2(:), b(:, :), v(:), ts_sw(:)
      call self%transform_qa_params(expiry, tenor, generate_ttms_grid([expiry]), a, t0, t1, t2, b, v, ts_sw)
      ok = all(t2 > 0.0_dp)
   end function mf_check_qa_kappa2

   !> year fraction of a tenor label
   real(dp) function get_frac(id) result(f)
      character(len=*), intent(in) :: id
      select case (trim(id))
      case ('3m'); f = 0.25_dp
      case ('6m'); f = 0.5_dp
      case ('1y'); f = 1.0_dp
      case ('2y'); f = 2.0_dp
      case ('3y'); f = 3.0_dp
      case ('4y'); f = 4.0_dp
      case ('5y'); f = 5.0_dp
      case ('7y'); f = 7.0_dp
      case ('10y'); f = 10.0_dp
      case ('31d'); f = 31.0_dp/365.0_dp
      case ('40d'); f = 40.0_dp/365.0_dp
      case ('66d'); f = 66.0_dp/365
      case ('75d'); f = 75.0_dp/365
      case ('84d'); f = 84.0_dp/365
      case ('87d'); f = 87.0_dp/365
      case ('103d'); f = 103.0_dp/365
      case ('156d'); f = 156.0_dp/365
      case ('194d'); f = 194.0_dp/365
      case default
         error stop 'id not found'
      end select
   end function get_frac

   !> keep only the expiries named by ids
   type(mf_rate_logsv_params_t) function mf_reduce(self, ids) result(p)
      class(mf_rate_logsv_params_t), intent(in) :: self
      character(len=*), intent(in) :: ids(:)
      real(dp), allocatable :: ttms(:)
      integer, allocatable :: idx(:)
      integer :: i, j
      ttms = [(get_frac(ids(i)), i = 1, size(ids))]
      allocate (idx(0))
      do i = 1, size(self%ts)
         if (any(ttms == self%ts(i))) idx = [idx, i]
      end do
      do j = 1, size(ttms)
         if (.not. any(self%ts == ttms(j))) error stop 'reduce: expiry not in the term structure'
      end do
      if (any(idx < 2)) error stop 'reduce: t = 0 cannot be selected'
      p%sigma0 = self%sigma0; p%theta = self%theta; p%kappa1 = self%kappa1; p%kappa2 = self%kappa2
      p%beta%ts = [0.0_dp, self%beta%ts(idx)]
      p%beta%xs = self%beta%xs(idx - 1, :)
      p%volvol%ts = [0.0_dp, self%volvol%ts(idx)]
      p%volvol%xs = self%volvol%xs(idx - 1, :)
      p%a = self%a(idx - 1, :)
      p%r = self%r
      p%basis = self%basis
      p%ccy = self%ccy
      p%vol_interpolation = self%vol_interpolation
      p%q = self%q
      p%has_q = self%has_q
      call p%init()
   end function mf_reduce

   !> replace the parameters of expiry interval idx (one-based) and refresh the derived matrices
   subroutine mf_update_params(self, idx, a_idx, beta_idx, volvol_idx, kappa1, kappa2, sigma0)
      class(mf_rate_logsv_params_t), intent(inout) :: self
      integer, intent(in) :: idx
      real(dp), intent(in), optional :: a_idx(:), beta_idx(:), volvol_idx, kappa1, kappa2, sigma0
      if (present(a_idx)) self%a(idx, :) = a_idx
      if (present(beta_idx)) self%beta%xs(idx, :) = beta_idx
      if (present(volvol_idx)) self%volvol%xs(idx, 1) = volvol_idx
      if (present(kappa1)) self%kappa1 = kappa1
      if (present(kappa2)) self%kappa2 = kappa2
      if (present(sigma0)) self%sigma0 = sigma0
      call self%init()
   end subroutine mf_update_params

end module svm_factor_hjm
