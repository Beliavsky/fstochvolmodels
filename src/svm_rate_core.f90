!> Interest-rate conventions and rates tools for the factor HJM pricers:
!>
!> * utils/rate_core.py: bracketing, piecewise-constant interpolation, swap schedules, the flat
!>   discount stubs, curve swap and Libor rates, maturity grids;
!> * pricers/factor_hjm/rate_evaluate.py: the one-factor Hull-White bond, annuity, swap rate
!>   (with four state derivatives) and Libor rate;
!> * absolute normal implied volatilities by the safeguarded Newton method of the
!>   vanilla_option_pricers package (Copyright (c) Artur Sepp, MIT License), with Jaeckel's
!>   stable normal time value;
!> * pricers/factor_hjm/rate_logsv_ivols.py: the SABR-type normal-vol expansion, its ATM
!>   alpha, the parabolic initial fit, the bounded fit, deltas and strikes from deltas;
!> * pricers/factor_hjm/double_exp_pricer.py: the double-exponential (tanh-sinh type) series
!>   of the inversion integrals, as an abstract problem type.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_rate_core
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: linspace, interp1, ncdf_exact
   use svm_least_squares, only: residual_function_t, least_squares_result_t, least_squares
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
   real(dp), parameter :: hw_meanrev = 0.025_dp   !< rate_evaluate.init_mean_rev

   public :: rate_bracket, pw_const, pw_const_row, default_swap_term_structure, futures_start_and_pmt, df_fast
   public :: generate_ttms_grid, curve_swap_rate, curve_libor_rate, rate_g, to_yearfrac
   public :: hw_df, hw_bond, hw_annuity, hw_swap_rate, hw_libor_rate
   public :: normal_otm_price, normal_implied_vol, normal_ivols_slice, normal_price
   public :: sabr_get_alpha, calc_logsv_ivols, fit_logsv_ivols, logsv_parab_fit, sabr_params_t
   public :: get_delta_at_strikes, infer_strikes_from_deltas, de_pricer, ndtri_rate

   !> SABR-type smile parameters (alpha, beta, total_vol, rho)
   type :: sabr_params_t
      real(dp) :: alpha = 0.0_dp, beta = 0.0_dp, total_vol = 0.0_dp, rho = 0.0_dp
   end type sabr_params_t

   !> problem of the double-exponential pricer: the integrand at the transform points p for
   !> each quote, and the map from integrated values to prices and implied vols
   type, abstract, public :: de_problem_t
   contains
      procedure(de_integrand_iface), deferred :: integrand
      procedure(de_transform_iface), deferred :: transform
   end type de_problem_t

   abstract interface
      subroutine de_integrand_iface(self, p, v)
         import :: de_problem_t, dp
         class(de_problem_t), intent(inout) :: self
         real(dp), intent(in) :: p(:)
         real(dp), allocatable, intent(out) :: v(:, :)   !< (size(p), quotes)
      end subroutine de_integrand_iface
      subroutine de_transform_iface(self, values, prices, ivols)
         import :: de_problem_t, dp
         class(de_problem_t), intent(inout) :: self
         real(dp), intent(in) :: values(:)
         real(dp), allocatable, intent(out) :: prices(:), ivols(:)
      end subroutine de_transform_iface
   end interface

   !> residuals of the SABR-type normal-vol fit
   type, extends(residual_function_t) :: sabr_fit_t
      real(dp), allocatable :: strikes(:), vols(:)
      real(dp) :: f0 = 0.0_dp, ttm = 0.0_dp, beta = 0.0_dp, shift = 0.0_dp
   contains
      procedure :: residual => sabr_residual
   end type sabr_fit_t

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   ! ---------------------------------------------------------------- rate_core

   !> 1-based index of the first element of ts at or above t, or 0 if none (error if throw)
   integer function rate_bracket(ts, t, throw) result(idx)
      real(dp), intent(in) :: ts(:), t
      logical, intent(in), optional :: throw
      integer :: i
      idx = 0
      do i = 1, size(ts)
         if (t <= ts(i)) then
            idx = i
            return
         end if
      end do
      if (present(throw)) then
         if (throw) error stop 't is not bracketed'
      end if
   end function rate_bracket

   !> piecewise-constant value of vs on the knots ts at t (rate_core.pw_const); vs has
   !> size(ts) - shift entries; an unbracketed t takes the last value (numpy index -1)
   real(dp) function pw_const(ts, vs, t, flat_extrapol, shift) result(v)
      real(dp), intent(in) :: ts(:), vs(:), t
      logical, intent(in), optional :: flat_extrapol
      integer, intent(in), optional :: shift
      integer :: sh, idx
      sh = 0
      if (present(shift)) sh = shift
      if (sh /= 0 .and. sh /= 1) error stop 'pw_const: shift must be 0 or 1'
      if (size(ts) - sh /= size(vs)) error stop 'abcsissas and ordinates must have same shape'
      idx = rate_bracket(ts(1 + sh:), t)
      if (idx == 0) idx = size(vs)
      v = vs(idx)
      if (present(flat_extrapol)) then
         if (flat_extrapol .and. t >= ts(size(ts))) v = vs(size(vs))
      end if
   end function pw_const

   !> row version of pw_const for vs(rows, columns)
   function pw_const_row(ts, vs, t, flat_extrapol, shift) result(v)
      real(dp), intent(in) :: ts(:), vs(:, :), t
      logical, intent(in), optional :: flat_extrapol
      integer, intent(in), optional :: shift
      real(dp) :: v(size(vs, 2))
      integer :: sh, idx
      sh = 0
      if (present(shift)) sh = shift
      if (size(ts) - sh /= size(vs, 1)) error stop 'abcsissas and ordinates must have same shape'
      idx = rate_bracket(ts(1 + sh:), t)
      if (idx == 0) idx = size(vs, 1)
      v = vs(idx, :)
      if (present(flat_extrapol)) then
         if (flat_extrapol .and. t >= ts(size(ts))) v = vs(size(vs, 1), :)
      end if
   end function pw_const_row

   !> annual payment dates np.arange(expiry, expiry + tenor + 1, 1)
   function default_swap_term_structure(expiry, tenor) result(ts)
      real(dp), intent(in) :: expiry, tenor
      real(dp), allocatable :: ts(:)
      integer :: n, i
      n = ceiling(((expiry + tenor + 1.0_dp) - expiry)/1.0_dp)
      ts = [(expiry + real(i, dp), i = 0, n - 1)]
   end function default_swap_term_structure

   subroutine futures_start_and_pmt(t0, lag, start, end, libor_tenor)
      real(dp), intent(in) :: t0, lag
      real(dp), intent(out) :: start, end
      real(dp), intent(in), optional :: libor_tenor
      start = t0 + lag
      end = start + 0.25_dp
      if (present(libor_tenor)) end = start + libor_tenor
   end subroutine futures_start_and_pmt

   !> hardcoded flat (USD 4.3%, JPY 0.8%) or Nelson-Siegel (USD_NS) discount stub
   elemental real(dp) function df_fast(t, ccy) result(df)
      real(dp), intent(in) :: t
      character(len=*), intent(in) :: ccy
      real(dp) :: r, lamda, tt
      tt = t
      if (ccy == 'USD') then
         r = 0.043_dp
      else if (ccy == 'JPY') then
         r = 0.008_dp
      else if (ccy == 'USD_NS') then
         lamda = 0.55_dp/12.0_dp
         tt = max(t, 1e-4_dp)
         r = 0.0436_dp + 0.013_dp*(1.0_dp - exp(-lamda*tt))/(lamda*tt) + &
             (-0.01_dp)*((1.0_dp - exp(-lamda*tt))/(lamda*tt) - exp(-lamda*tt))
      else
         error stop 'df_fast: unsupported currency'
      end if
      df = exp(-r*tt)
   end function df_fast

   !> union of 11-point uniform grids between consecutive maturities, starting at zero
   function generate_ttms_grid(ttms, nb_pts) result(g)
      real(dp), intent(in) :: ttms(:)
      integer, intent(in), optional :: nb_pts
      real(dp), allocatable :: g(:), seg(:)
      real(dp) :: t0
      integer :: n, i
      n = 11
      if (present(nb_pts)) n = nb_pts
      g = [0.0_dp]
      t0 = 0.0_dp
      do i = 1, size(ttms)
         seg = linspace(t0, ttms(i), n)
         g = [g, seg(2:)]
         t0 = ttms(i)
      end do
   end function generate_ttms_grid

   !> curve par swap rate of the schedule ts_sw seen at t (rate_core.swap_rate)
   real(dp) function curve_swap_rate(ccy, t, ts_sw) result(v)
      character(len=*), intent(in) :: ccy
      real(dp), intent(in) :: t, ts_sw(:)
      real(dp) :: den, num
      integer :: i
      den = 0.0_dp
      do i = 2, size(ts_sw)
         den = den + (ts_sw(i) - ts_sw(i - 1))*df_fast(ts_sw(i), ccy)/df_fast(t, ccy)
      end do
      num = df_fast(ts_sw(1), ccy)/df_fast(t, ccy) - df_fast(ts_sw(size(ts_sw)), ccy)/df_fast(t, ccy)
      v = num/den
   end function curve_swap_rate

   real(dp) function curve_libor_rate(ccy, t, tenor) result(v)
      character(len=*), intent(in) :: ccy
      real(dp), intent(in) :: t, tenor
      v = 1.0_dp/tenor*(df_fast(t, ccy)/df_fast(t + tenor, ccy) - 1.0_dp)
   end function curve_libor_rate

   !> Hull-White factor G(t, T) = (1 - exp(-k (T - t))) / k
   elemental real(dp) function rate_g(k, t, tt) result(g)
      real(dp), intent(in) :: k, t, tt
      g = (1.0_dp - exp(-k*(tt - t)))/k
   end function rate_g

   elemental real(dp) function to_yearfrac(d1, d2)
      real(dp), intent(in) :: d1, d2
      to_yearfrac = d2 - d1
   end function to_yearfrac

   ! ---------------------------------------------------------------- rate_evaluate (Hull-White)

   !> flat discount curve of rate_evaluate.Discount (USD 4.3%, JPY 0.8%)
   elemental real(dp) function hw_df(d, ccy) result(df)
      real(dp), intent(in) :: d
      character(len=*), intent(in), optional :: ccy
      real(dp) :: r
      r = 0.043_dp
      if (present(ccy)) then
         if (ccy == 'JPY') then
            r = 0.008_dp
         else if (ccy /= 'USD') then
            error stop 'Discount: unsupported currency'
         end if
      end if
      df = exp(-r*to_yearfrac(0.0_dp, d))
   end function hw_df

   !> zero-coupon bond of Eq. (15) with mean reversion 0.025 times (-G)^m
   elemental real(dp) function hw_bond(t, tt, x, y, m, ccy) result(b)
      real(dp), intent(in) :: t, tt, x, y
      integer, intent(in) :: m
      character(len=*), intent(in), optional :: ccy
      real(dp) :: g
      if (m < 0 .or. m > 4) error stop 'parameter m must be 0,1,2,3,4'
      g = (1.0_dp - exp(-hw_meanrev*(tt - t)))/hw_meanrev
      b = hw_df(tt, ccy)/hw_df(t, ccy)*exp(-g*x - 0.5_dp*g**2*y)
      b = b*(-g)**m
   end function hw_bond

   !> annuity of a swap schedule with the Hull-White bond (rate_evaluate.annuity)
   real(dp) function hw_annuity(t, ts_sw, x, y, m) result(a)
      real(dp), intent(in) :: t, ts_sw(:), x, y
      integer, intent(in) :: m
      integer :: i
      a = 0.0_dp
      do i = 2, size(ts_sw)
         a = a + (ts_sw(i) - ts_sw(i - 1))*hw_bond(t, ts_sw(i), x, y, m)
      end do
   end function hw_annuity

   !> par swap rate of Eq. (28) and its first four state derivatives (rate_evaluate.swap_rate)
   function hw_swap_rate(t, ts_sw, x, y) result(v)
      real(dp), intent(in) :: t, ts_sw(:), x, y
      real(dp) :: v(0:4)
      real(dp) :: d(0:4), nu(0:4)
      integer :: i, m, n
      n = size(ts_sw)
      d = 0.0_dp
      do i = 2, n
         do m = 0, 4
            d(m) = d(m) + (ts_sw(i) - ts_sw(i - 1))*hw_bond(t, ts_sw(i), x, y, m)
         end do
      end do
      do m = 0, 4
         nu(m) = hw_bond(t, ts_sw(1), x, y, m) - hw_bond(t, ts_sw(n), x, y, m)
      end do
      v(0) = nu(0)/d(0)
      v(1) = nu(1)/d(0) - (nu(0)*d(1))/d(0)**2
      v(2) = (-2*nu(1)*d(1))/d(0)**2 + nu(2)/d(0) + nu(0)*((2*d(1)**2)/d(0)**3 - d(2)/d(0)**2)
      v(3) = (-3*d(1)*nu(2))/d(0)**2 + 3*nu(1)*((2*d(1)**2)/d(0)**3 - d(2)/d(0)**2) + nu(3)/d(0) + &
             nu(0)*((-6*d(1)**3)/d(0)**4 + (6*d(1)*d(2))/d(0)**3 - d(3)/d(0)**2)
      v(4) = (24*nu(0)*d(1)**4 - 12*d(0)*d(1)**2*(2*nu(1)*d(1) + 3*nu(0)*d(2)) + 2*d(0)**2*(6*d(1)**2*nu(2) + &
              3*nu(0)*d(2)**2 + 4*d(1)*(3*nu(1)*d(2) + nu(0)*d(3))) + d(0)**4*nu(4) - &
              d(0)**3*(6*nu(2)*d(2) + 4*d(1)*nu(3) + 4*nu(1)*d(3) + nu(0)*d(4)))/d(0)**5
   end function hw_swap_rate

   real(dp) function hw_libor_rate(t, t_start, t_end, x, y) result(v)
      real(dp), intent(in) :: t, t_start, t_end, x, y
      v = 1.0_dp/(t_end - t_start)*(hw_bond(t, t_start, x, y, 0)/hw_bond(t, t_end, x, y, 0) - 1.0_dp)
   end function hw_libor_rate

   ! ---------------------------------------------------------------- normal implied volatility

   pure real(dp) function erfcx_cody(x) result(r)
      real(dp), intent(in) :: x
      real(dp), parameter :: cc(9) = [0.5641884969886701_dp, 8.883149794388377_dp, 66.11919063714163_dp, &
                                      298.6351381974001_dp, 881.952221241769_dp, 1712.0476126340707_dp, &
                                      2051.0783778260716_dp, 1230.3393547979972_dp, 2.1531153547440383e-08_dp]
      real(dp), parameter :: dd(8) = [15.744926110709835_dp, 117.6939508913125_dp, 537.1811018620099_dp, &
                                      1621.3895745666903_dp, 3290.7992357334597_dp, 4362.619090143247_dp, &
                                      3439.3676741437216_dp, 1230.3393548037495_dp]
      real(dp), parameter :: pp(6) = [0.30532663496123236_dp, 0.36034489994980445_dp, 0.12578172611122926_dp, &
                                      0.016083785148742275_dp, 0.0006587491615298378_dp, 0.016315387137302097_dp]
      real(dp), parameter :: qq(5) = [2.568520192289822_dp, 1.8729528499234604_dp, 0.5279051029514285_dp, &
                                      0.06051834131244132_dp, 0.0023352049762686918_dp]
      real(dp) :: num, den, w
      integer :: i
      if (x < 0.46875_dp) then
         r = exp(x*x)*erfc(x)
      else if (x <= 4.0_dp) then
         num = cc(9)*x; den = x
         do i = 1, 7
            num = (num + cc(i))*x
            den = (den + dd(i))*x
         end do
         r = (num + cc(8))/(den + dd(8))
      else if (x > 6.71e7_dp) then
         r = 0.56418958354775628695_dp/x
      else
         w = (1.0_dp/x)*(1.0_dp/x)
         num = pp(6)*w; den = w
         do i = 1, 4
            num = (num + pp(i))*w
            den = (den + qq(i))*w
         end do
         r = (0.56418958354775628695_dp - w*(num + pp(5))/(den + qq(5)))/x
      end if
   end function erfcx_cody

   !> 1 + h Phi(h)/phi(h) for nonpositive h without tail cancellation (Jaeckel)
   pure real(dp) function yprime(h) result(r)
      real(dp), intent(in) :: h
      real(dp) :: w, tail
      if (h < -4.0_dp) then
         w = 1.0_dp/(h*h)
         tail = w*(-2.9999999999994663866_dp + w*(-1.7556263323542206288e2_dp + w*(-3.4735035445495633334e3_dp &
                + w*(-2.7805745693864308643e4_dp + w*(-8.3836021460741980839e4_dp - 6.6818249032616849037e4_dp* &
                w)))))/(1 + w*(6.3520877744831739102e1_dp + w*(1.4404389037604337538e3_dp + w* &
                (1.4562545638507033944e4_dp + w*(6.6886794165651675684e4_dp + w*(1.2569970380923908488e5_dp + &
                6.9286518679803751694e4_dp*w))))))
         r = w*(1.0_dp + tail)
      else if (h <= -0.46875_dp) then
         r = (1.0000000000594317229_dp - h*(6.1911449879694112749e-1_dp - h*(2.2180844736576013957e-1_dp - &
             h*(4.5650900351352987865e-2_dp - h*(5.545521007735379052e-3_dp - h* &
             (3.0717392274913902347e-4_dp - h*(4.2766597835908713583e-8_dp + 8.4592436406580605619e-10_dp* &
             h)))))))/(1 - h*(1.8724286369589162071_dp - h*(1.5685497236077651429_dp - h* &
             (7.6576489836589035112e-1_dp - h*(2.3677701403094640361e-1_dp - h* &
             (4.6762548903194957675e-2_dp - h*(5.5290453576936595892e-3_dp - 3.0822020417927147113e-4_dp* &
             h)))))))
      else
         r = 1.0_dp + h*1.2533141373155002512078826424055226265_dp* &
             erfcx_cody(-(1.0_dp/1.4142135623730950488016887242096980786_dp)*h)
      end if
   end function yprime

   pure real(dp) function npdf_v(x)
      real(dp), intent(in) :: x
      npdf_v = 0.3989422804014327_dp*exp(-0.5_dp*x*x)
   end function npdf_v

   !> normal time value with no CDF subtraction
   pure real(dp) function normal_otm_price(distance, sdev) result(p)
      real(dp), intent(in) :: distance, sdev
      real(dp) :: d
      if (sdev <= 0.0_dp) then
         p = 0.0_dp
         return
      end if
      d = distance/sdev
      p = sdev*npdf_v(d)*yprime(-d)
   end function normal_otm_price

   !> Bachelier forward price of a call ('C') or put ('P')
   elemental real(dp) function normal_price(forward, strike, ttm, vol, optiontype, discfactor) result(p)
      real(dp), intent(in) :: forward, strike, ttm, vol
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: sdev, d, df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sdev = vol*sqrt(ttm)
      d = (forward - strike)/sdev
      if (optiontype == 'C' .or. optiontype == 'IC') then
         p = df*((forward - strike)*ncdf_exact(d) + sdev*npdf_v(d))
      else
         p = df*((forward - strike)*(ncdf_exact(d) - 1.0_dp) + sdev*npdf_v(d))
      end if
   end function normal_price

   !> absolute normal implied vol by safeguarded Newton (vanilla_option_pricers)
   real(dp) function normal_implied_vol(forward, ttm, strike, given_price, discfactor, optiontype, tol, vol_lower, &
                                        vol_upper, max_iters, is_bounds_to_nan) result(rts)
      real(dp), intent(in) :: forward, ttm, strike, given_price
      real(dp), intent(in), optional :: discfactor, tol, vol_lower, vol_upper
      character(len=*), intent(in), optional :: optiontype
      integer, intent(in), optional :: max_iters
      logical, intent(in), optional :: is_bounds_to_nan
      real(dp) :: df, tl, lo, hi, target, sqrt_ttm, distance, f_lo, f_hi, xl, xh, dx_old, dx, f, sdev, dfv, temp
      character(len=2) :: ot
      integer :: it, mi
      logical :: to_nan
      df = 1.0_dp; tl = 1e-8_dp; lo = 1e-8_dp; hi = 1e4_dp; ot = 'C'; mi = 100; to_nan = .true.
      if (present(discfactor)) df = discfactor
      if (present(tol)) tl = tol
      if (present(vol_lower)) lo = vol_lower
      if (present(vol_upper)) hi = vol_upper
      if (present(optiontype)) ot = optiontype
      if (present(max_iters)) mi = max_iters
      if (present(is_bounds_to_nan)) to_nan = is_bounds_to_nan
      if (given_price /= given_price .or. given_price <= 0.0_dp) then
         rts = merge(nan(), lo, to_nan)
         return
      end if
      target = given_price
      if ((ot == 'C' .or. ot == 'IC') .and. strike < forward) then
         target = given_price - df*(forward - strike)
      else if ((ot == 'P' .or. ot == 'IP') .and. strike > forward) then
         target = given_price - df*(strike - forward)
      end if
      if (target <= 0.0_dp) then
         rts = merge(nan(), lo, to_nan)
         return
      end if
      if (ot /= 'C' .and. ot /= 'P' .and. ot /= 'IC' .and. ot /= 'IP') error stop 'optiontype'
      sqrt_ttm = sqrt(ttm)
      distance = abs(forward - strike)
      f_lo = df*normal_otm_price(distance, lo*sqrt_ttm) - target
      f_hi = df*normal_otm_price(distance, hi*sqrt_ttm) - target
      if ((f_lo > 0.0_dp .and. f_hi > 0.0_dp) .or. (f_lo < 0.0_dp .and. f_hi < 0.0_dp)) then
         if (to_nan) then
            rts = nan()
         else
            rts = merge(lo, hi, f_lo > 0.0_dp)
         end if
         return
      end if
      if (f_lo < 0.0_dp) then
         xl = lo; xh = hi
      else
         xl = hi; xh = lo
      end if
      rts = 0.5_dp*(lo + hi)
      dx_old = abs(hi - lo)
      dx = dx_old
      f = df*normal_otm_price(distance, rts*sqrt_ttm) - target
      sdev = rts*sqrt_ttm
      dfv = df*npdf_v((forward - strike)/sdev)*sqrt_ttm
      do it = 1, mi
         if (((rts - xh)*dfv - f)*((rts - xl)*dfv - f) > 0.0_dp .or. abs(2.0_dp*f) > abs(dx_old*dfv)) then
            dx_old = dx
            dx = 0.5_dp*(xh - xl)
            rts = xl + dx
            if (xl == rts) exit
         else
            dx_old = dx
            dx = f/dfv
            temp = rts
            rts = rts - dx
            if (temp == rts) exit
         end if
         if (abs(dx) < tl) exit
         f = df*normal_otm_price(distance, rts*sqrt_ttm) - target
         sdev = rts*sqrt_ttm
         dfv = df*npdf_v((forward - strike)/sdev)*sqrt_ttm
         if (f < 0.0_dp) then
            xl = rts
         else
            xh = rts
         end if
      end do
   end function normal_implied_vol

   !> normal implied vols of a slice of prices at one expiry
   function normal_ivols_slice(ttm, forward, discfactor, strikes, optiontypes, prices) result(vols)
      real(dp), intent(in) :: ttm, forward, discfactor, strikes(:), prices(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp) :: vols(size(strikes))
      integer :: i
      do i = 1, size(strikes)
         vols(i) = normal_implied_vol(forward, ttm, strikes(i), prices(i), discfactor, trim(optiontypes(i)))
      end do
   end function normal_ivols_slice

   ! ---------------------------------------------------------------- rate_logsv_ivols

   !> SABR alpha from an ATM normal vol: the real root of the cubic closest to vol/(f+shift)^beta
   real(dp) function sabr_get_alpha(f0, ttm, vol_atm, beta, rho, total_vol, shift) result(alpha)
      real(dp), intent(in) :: f0, ttm, vol_atm, beta, rho, total_vol, shift
      real(dp) :: fpb, omega, a, c, d, guess, roots(3), best, z
      integer :: nr, i, it
      fpb = (f0 + shift)**beta
      omega = -1.0_dp/8*beta*(2.0_dp - beta)/(f0 + shift)**(2.0_dp - 2.0_dp*beta)
      a = 1.0_dp/3*ttm*fpb*omega
      c = fpb + 1.0_dp/24*ttm*fpb*total_vol**2*(2.0_dp - 3.0_dp*rho**2)
      d = -vol_atm
      guess = vol_atm/(f0 + shift)**beta
      if (a == 0.0_dp) then
         alpha = -d/c
         return
      end if
      call depressed_cubic_roots(c/a, d/a, roots, nr)
      best = huge(1.0_dp)
      alpha = nan()
      do i = 1, nr
         z = roots(i)
         do it = 1, 3   ! Newton polish of a z^3 + c z + d
            if (3*a*z*z + c == 0.0_dp) exit
            z = z - (a*z**3 + c*z + d)/(3*a*z*z + c)
         end do
         if (abs(z - guess) < best) then
            best = abs(z - guess)
            alpha = z
         end if
      end do
   end function sabr_get_alpha

   !> real roots of z^3 + p z + q
   subroutine depressed_cubic_roots(p, q, roots, nr)
      real(dp), intent(in) :: p, q
      real(dp), intent(out) :: roots(3)
      integer, intent(out) :: nr
      real(dp) :: disc, r, phi, u, v, m
      integer :: k
      disc = (q/2.0_dp)**2 + (p/3.0_dp)**3
      if (disc > 0.0_dp) then
         u = -q/2.0_dp + sqrt(disc)
         v = -q/2.0_dp - sqrt(disc)
         roots(1) = sign(abs(u)**(1.0_dp/3.0_dp), u) + sign(abs(v)**(1.0_dp/3.0_dp), v)
         nr = 1
      else
         m = 2.0_dp*sqrt(-p/3.0_dp)
         if (m == 0.0_dp) then
            roots(1) = 0.0_dp
            nr = 1
            return
         end if
         r = 3.0_dp*q/(p*m)
         phi = acos(max(-1.0_dp, min(1.0_dp, r)))/3.0_dp
         do k = 0, 2
            roots(k + 1) = m*cos(phi - 2.0_dp*pi*k/3.0_dp)
         end do
         nr = 3
      end if
   end subroutine depressed_cubic_roots

   !> SABR-type normal implied volatilities (calc_logsv_ivols)
   function calc_logsv_ivols(strikes, f0, ttm, alpha, rho, total_vol, beta, shift, is_alpha_atmvol) result(ivols)
      real(dp), intent(in) :: strikes(:), f0, ttm, alpha, rho, total_vol, beta, shift
      logical, intent(in), optional :: is_alpha_atmvol
      real(dp) :: ivols(size(strikes))
      real(dp), parameter :: tol = 1e-6_dp
      real(dp) :: al, k, zeta, omega, m1, y_zeta, e_zeta, theta_zeta, zbyz, mult
      integer :: i
      if (.not. f0 > 0.0_dp) error stop 'calc_logsv_ivols: f0 must be positive'
      if (.not. all(strikes + shift > 0.0_dp)) error stop 'strike + shift must be positive'
      if (beta < 0.0_dp .or. beta > 1.0_dp) error stop 'calc_logsv_ivols: beta must lie in [0, 1]'
      al = alpha
      if (present(is_alpha_atmvol)) then
         if (is_alpha_atmvol) al = sabr_get_alpha(f0, ttm, alpha, beta, rho, total_vol, shift)
      end if
      do i = 1, size(strikes)
         k = strikes(i)
         if ((1.0_dp - beta) >= 1e-3_dp) then
            zeta = total_vol/al*((k + shift)**(1.0_dp - beta) - (f0 + shift)**(1.0_dp - beta))/(1.0_dp - beta)
            omega = -1.0_dp/8*beta*(2.0_dp - beta)/(f0 + shift)**(2.0_dp - 2.0_dp*beta)
            if (abs(k - f0) > tol) then
               m1 = (1.0_dp - beta)*(k - f0)/((k + shift)**(1.0_dp - beta) - (f0 + shift)**(1.0_dp - beta))
            else
               m1 = (f0 + shift)**beta
            end if
         else
            zeta = total_vol/al*log((k + shift)/(f0 + shift))
            omega = -1.0_dp/8
            if (abs(k - f0) > tol) then
               m1 = (k - f0)/log((k + shift)/(f0 + shift))
            else
               m1 = (f0 + shift)**beta
            end if
         end if
         y_zeta = log((rho + zeta + sqrt(1 + 2.0_dp*rho*zeta + zeta**2))/(1.0_dp + rho))
         e_zeta = sqrt(1.0_dp + 2.0_dp*rho*zeta + zeta**2)
         if (abs(k - f0) > tol) then
            theta_zeta = total_vol**2/24.0_dp*(-1 + 3.0_dp*(rho + zeta - rho*e_zeta)/(y_zeta*e_zeta)) + &
                         omega*al**2/6.0_dp*(1.0_dp - rho**2 + ((rho + zeta)*e_zeta - rho)/y_zeta)
            zbyz = zeta/y_zeta
         else
            theta_zeta = total_vol**2/24.0_dp*(2.0_dp - 3.0_dp*rho**2) + omega*al**2/3.0_dp
            zbyz = 1.0_dp
         end if
         if (theta_zeta >= 0.0_dp) then
            mult = 1.0_dp + theta_zeta*ttm
         else
            mult = 1.0_dp/(1.0_dp - theta_zeta*ttm)
         end if
         ivols(i) = al*m1*zbyz*mult
      end do
   end function calc_logsv_ivols

   !> parabolic ATM initial fit of alpha, total_vol and rho
   type(sabr_params_t) function logsv_parab_fit(strikes, mid_vols, f0, beta, shift, strike_step) result(sp)
      real(dp), intent(in) :: strikes(:), mid_vols(:), f0, beta, shift
      real(dp), intent(in), optional :: strike_step
      real(dp) :: st, v0, vm, vp, v1, v2, tv2
      st = 0.001_dp
      if (present(strike_step)) st = strike_step
      v0 = interp1(f0, strikes, mid_vols)
      vm = interp1(f0 - st, strikes, mid_vols)
      vp = interp1(f0 + st, strikes, mid_vols)
      v1 = (vp - vm)/(2.0_dp*st)
      v2 = (vp - 2.0_dp*v0 + vm)/(st**2)
      v1 = v1*(f0 + shift)
      v2 = (f0 + shift)**2*v2 + v1
      sp%alpha = v0/(f0 + shift)**beta
      tv2 = 1.0_dp/(f0 + shift)**2.0_dp*(v0**2*(beta - 1.0_dp)**2.0_dp + 6.0_dp*v1**2 + 6*v0*(v1 - beta*v1 + v2))
      sp%total_vol = sqrt(tv2)
      sp%rho = (v0 - beta*v0 + 2.0_dp*v1)/sp%total_vol/(f0 + shift)
      sp%beta = beta
   end function logsv_parab_fit

   function sabr_residual(self, x) result(r)
      class(sabr_fit_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: r(:)
      r = calc_logsv_ivols(self%strikes, self%f0, self%ttm, x(1), x(3), x(2), self%beta, self%shift) - self%vols
   end function sabr_residual

   !> bounded least-squares fit of (alpha, total_vol, rho) to a slice of normal vols
   !> (projected Levenberg-Marquardt in place of scipy curve_fit's trust-region reflective)
   type(sabr_params_t) function fit_logsv_ivols(strikes, mid_vols, f0, beta, shift, ttm) result(fp)
      real(dp), intent(in) :: strikes(:), mid_vols(:), f0, beta, shift, ttm
      type(sabr_params_t) :: atm
      type(sabr_fit_t) :: fn
      type(least_squares_result_t) :: res
      real(dp) :: lb(3), ub(3), p0(3)
      atm = logsv_parab_fit(strikes, mid_vols, f0, beta, shift)
      lb = [0.001_dp, 0.01_dp, -0.999_dp]
      ub = [3.0_dp*atm%alpha, 5.0_dp, 0.999_dp]
      if (atm%rho == atm%rho) then
         atm%rho = max(-0.99_dp, min(0.99_dp, atm%rho))
      else
         atm%rho = 0.0_dp
      end if
      if (atm%total_vol == atm%total_vol) then
         atm%total_vol = max(0.01_dp, min(3.0_dp, atm%total_vol))
      else
         atm%total_vol = 0.1_dp
      end if
      p0 = [atm%alpha, atm%total_vol, atm%rho]
      fn%strikes = strikes
      fn%vols = mid_vols
      fn%f0 = f0; fn%ttm = ttm; fn%beta = beta; fn%shift = shift
      res = least_squares(fn, p0, lb, ub, ftol=1e-12_dp, xtol=1e-12_dp, gtol=1e-12_dp, max_nfev=2000)
      fp = sabr_params_t(res%x(1), beta, res%x(2), res%x(3))
   end function fit_logsv_ivols

   !> normal-model deltas at the strikes from the smile
   function get_delta_at_strikes(strikes, f0, ttm, sigma0, rho, total_vol, beta, shift, optiontypes) result(deltas)
      real(dp), intent(in) :: strikes(:), f0, ttm, sigma0, rho, total_vol, beta, shift
      character(len=*), intent(in), optional :: optiontypes(:)
      real(dp) :: deltas(size(strikes)), vst(size(strikes)), d(size(strikes))
      integer :: i
      vst = sqrt(ttm)*calc_logsv_ivols(strikes, f0, ttm, sigma0, rho, total_vol, beta, shift)
      d = (f0 - strikes)/vst
      do i = 1, size(strikes)
         deltas(i) = ncdf_exact(d(i))
         if (present(optiontypes)) then
            if (optiontypes(i) /= 'C') deltas(i) = ncdf_exact(d(i)) - 1.0_dp
         end if
      end do
   end function get_delta_at_strikes

   !> standard normal quantile (Acklam with two Newton refinements)
   elemental real(dp) function ndtri_rate(p) result(x)
      real(dp), intent(in) :: p
      real(dp), parameter :: a(6) = [-3.969683028665376e+01_dp, 2.209460984245205e+02_dp, -2.759285104469687e+02_dp, &
                                     1.383577518672690e+02_dp, -3.066479806614716e+01_dp, 2.506628277459239e+00_dp]
      real(dp), parameter :: b(5) = [-5.447609879822406e+01_dp, 1.615858368580409e+02_dp, -1.556989798598866e+02_dp, &
                                     6.680131188771972e+01_dp, -1.328068155288572e+01_dp]
      real(dp), parameter :: c(6) = [-7.784894002430293e-03_dp, -3.223964580411365e-01_dp, -2.400758277161838e+00_dp, &
                                     -2.549732539343734e+00_dp, 4.374664141464968e+00_dp, 2.938163982698783e+00_dp]
      real(dp), parameter :: d(4) = [7.784695709041462e-03_dp, 3.224671290700398e-01_dp, 2.445134137142996e+00_dp, &
                                     3.754408661907416e+00_dp]
      real(dp) :: q, r, e
      integer :: it
      if (p < 0.02425_dp) then
         q = sqrt(-2.0_dp*log(p))
         x = (((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
      else if (p > 1.0_dp - 0.02425_dp) then
         q = sqrt(-2.0_dp*log(1.0_dp - p))
         x = -(((((c(1)*q + c(2))*q + c(3))*q + c(4))*q + c(5))*q + c(6))/((((d(1)*q + d(2))*q + d(3))*q + d(4))*q + 1.0_dp)
      else
         q = p - 0.5_dp
         r = q*q
         x = (((((a(1)*r + a(2))*r + a(3))*r + a(4))*r + a(5))*r + a(6))*q/ &
             (((((b(1)*r + b(2))*r + b(3))*r + b(4))*r + b(5))*r + 1.0_dp)
      end if
      do it = 1, 2
         e = 0.5_dp*erfc(-x/sqrt(2.0_dp)) - p
         x = x - e*sqrt(2.0_dp*pi)*exp(0.5_dp*x*x)
      end do
   end function ndtri_rate

   !> strikes whose smile deltas equal the given deltas (root bracketed in [-shift + 1e-4, 20 f0];
   !> the forward when no root is bracketed, as Python)
   function infer_strikes_from_deltas(deltas, f0, ttm, sigma0, rho, total_vol, beta, shift) result(strikes)
      real(dp), intent(in) :: deltas(:), f0, ttm, sigma0, rho, total_vol, beta, shift
      real(dp) :: strikes(size(deltas))
      real(dp) :: target, a, b, fa, fb, c, fc, s, d, e, tol, m, p, q, r
      integer :: i, it
      do i = 1, size(deltas)
         if (deltas(i) >= 0.0_dp) then
            target = ndtri_rate(deltas(i))
         else
            target = ndtri_rate(1.0_dp + deltas(i))
         end if
         a = -shift + 0.0001_dp
         b = 20.0_dp*f0
         fa = fn(a)
         fb = fn(b)
         if (fa*fb > 0.0_dp .or. fa /= fa .or. fb /= fb) then
            strikes(i) = f0
            cycle
         end if
         ! Brent's method (scipy brentq/brenth share bracketing and tolerances)
         c = a; fc = fa; d = b - a; e = d
         do it = 1, 200
            if (fb*fc > 0.0_dp) then
               c = a; fc = fa; d = b - a; e = d
            end if
            if (abs(fc) < abs(fb)) then
               a = b; b = c; c = a
               fa = fb; fb = fc; fc = fa
            end if
            tol = 2.0_dp*epsilon(1.0_dp)*abs(b) + 0.5_dp*2e-12_dp
            m = 0.5_dp*(c - b)
            if (abs(m) <= tol .or. fb == 0.0_dp) exit
            if (abs(e) >= tol .and. abs(fa) > abs(fb)) then
               s = fb/fa
               if (a == c) then
                  p = 2.0_dp*m*s; q = 1.0_dp - s
               else
                  q = fa/fc; r = fb/fc
                  p = s*(2.0_dp*m*q*(q - r) - (b - a)*(r - 1.0_dp))
                  q = (q - 1.0_dp)*(r - 1.0_dp)*(s - 1.0_dp)
               end if
               if (p > 0.0_dp) then
                  q = -q
               else
                  p = -p
               end if
               if (2.0_dp*p < min(3.0_dp*m*q - abs(tol*q), abs(e*q))) then
                  e = d; d = p/q
               else
                  d = m; e = m
               end if
            else
               d = m; e = m
            end if
            a = b; fa = fb
            if (abs(d) > tol) then
               b = b + d
            else
               b = b + sign(tol, m)
            end if
            fb = fn(b)
         end do
         strikes(i) = b
      end do
   contains
      real(dp) function fn(k)
         real(dp), intent(in) :: k
         real(dp) :: v(1)
         v = calc_logsv_ivols([k], f0, ttm, sigma0, rho, total_vol, beta, shift)
         fn = (f0 - k)/(sqrt(ttm)*v(1)) - target
      end function fn
   end function infer_strikes_from_deltas

   ! ---------------------------------------------------------------- double-exponential pricer

   !> w_k f(x_k) rows of the DE scheme at the abscissae x (x_k = exp(pi/2 sinh x))
   subroutine de_terms(prob, x, val)
      class(de_problem_t), intent(inout) :: prob
      real(dp), intent(in) :: x(:)
      real(dp), allocatable, intent(out) :: val(:, :)
      real(dp) :: ex(size(x)), sh(size(x)), ch(size(x)), es(size(x)), w(size(x))
      integer :: i
      ex = exp(x)
      sh = 0.5_dp*(ex - 1.0_dp/ex)
      ch = 0.5_dp*(ex + 1.0_dp/ex)
      es = exp(0.5_dp*pi*sh)
      w = 0.5_dp*pi*ch*es
      call prob%integrand(es, val)
      do i = 1, size(x)
         val(i, :) = val(i, :)*w(i)
      end do
   end subroutine de_terms

   !> value an option slice by the double-exponential series (de_pricer)
   subroutine de_pricer(prob, prices, ivols)
      class(de_problem_t), intent(inout) :: prob
      real(dp), allocatable, intent(out) :: prices(:), ivols(:)
      real(dp), parameter :: eps0 = 1e-6_dp, eps = 1e-6_dp
      integer, parameter :: maxlev = 7
      real(dp) :: h, err_ivol
      real(dp), allocatable :: s(:), val(:, :), prev(:), ivs_prev(:), cur(:), ivs(:), s1(:), s2(:), tmp(:)
      integer :: n1, n2, m
      logical :: rel_diff
      h = 0.5_dp
      call de_terms(prob, [0.0_dp], val)
      s = val(1, :)
      call trunc_index(h, s, n1)
      call trunc_index(-h, s, n2)
      prev = h*s
      call prob%transform(prev, tmp, ivs_prev)
      cur = prev
      ivs = ivs_prev
      err_ivol = 1.0_dp
      do m = 1, maxlev - 1
         h = h/2.0_dp
         s1 = part_sum(h, n1)
         s2 = part_sum(-h, n2)
         cur = 0.5_dp*prev + h*(s1 + s2)
         call prob%transform(cur, tmp, ivs)
         err_ivol = sqrt(sum((ivs - ivs_prev)**2))
         rel_diff = sqrt(sum((cur - prev)**2)) <= eps*sqrt(sum(cur**2))
         if (rel_diff .or. err_ivol <= 1e-6_dp) exit
         prev = cur
         ivs_prev = ivs
         n1 = 2*n1
         n2 = 2*n2
      end do
      call prob%transform(cur, prices, tmp)
      ivols = ivs
   contains
      subroutine trunc_index(h2, s, k)
         real(dp), intent(in) :: h2
         real(dp), intent(inout) :: s(:)
         integer, intent(out) :: k
         real(dp) :: x
         real(dp), allocatable :: xi(:, :)
         x = h2
         do k = 1, 11
            call de_terms(prob, [x], xi)
            s = s + xi(1, :)
            if (all(abs(xi(1, :)) <= eps0*abs(s))) return
            x = x + 1.0_dp*h2
         end do
         k = 11
      end subroutine trunc_index
      function part_sum(h2, n) result(ps)
         real(dp), intent(in) :: h2
         integer, intent(in) :: n
         real(dp), allocatable :: ps(:), fv(:, :)
         integer :: j
         call de_terms(prob, [(h2 + real(j, dp)*2.0_dp*h2, j = 0, n - 1)], fv)
         allocate (ps(size(fv, 2)))
         ps = 0.0_dp
         do j = 1, n
            ps = ps + fv(j, :)
         end do
      end function part_sum
   end subroutine de_pricer

end module svm_rate_core
