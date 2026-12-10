!> Student-t terminal-distribution model of the arithmetic return: the terminal asset is
!> the positive part of spot (1 + mu T + e), with e Student-t of nu > 2 degrees of freedom
!> and variance vol^2 T, so the floor creates an atom at zero (default).
!>
!> Translates models/tdist/{params,distribution}.py, pricers/tdist/analytics.py and
!> pricers/tdist_pricer.py (TdistPricer, TdistTerminalModel, tdist_vanilla_chain_pricer).
!> The regularized incomplete beta function (scipy.special.betainc) is evaluated by its
!> continued fraction with the modified Lentz method; the martingale drift (scipy fsolve)
!> is solved to machine precision by a safeguarded secant/bisection method.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_tdist
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, flatten
   use svm_option_chain, only: option_chain_t
   use svm_optimize, only: objective_t, minimize_slsqp
   implicit none
   private

   real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp

   !> TdistParams: parameters fixed to one maturity ttm
   type, public :: tdist_params_t
      real(dp) :: drift = 0.0_dp
      real(dp) :: vol = 0.2_dp
      real(dp) :: nu = 3.0_dp
      real(dp) :: ttm = 0.25_dp
   end type tdist_params_t

   type, extends(objective_t) :: tdist_objective_t
      type(option_chain_t) :: chain
      real(dp), allocatable :: market_vols(:), weights(:)
      real(dp) :: ttm = 0.0_dp, rf_rate = 0.0_dp
   contains
      procedure :: f => tdist_objective_f
   end type tdist_objective_t

   public :: betainc, compute_upsilon, pdf_tdist, cdf_tdist, cum_mean_tdist, imply_drift_tdist
   public :: compute_default_prob_tdist, compute_forward_tdist, compute_vanilla_price_tdist
   public :: infer_implied_vol_tdist, infer_tdist_implied_vols_from_model_slice_prices
   public :: tdist_vanilla_chain_pricer, tdist_price_chain, tdist_compute_model_ivols_for_chain
   public :: tdist_calibrate_model_params_to_chain_slice, tdist_calibrate_model_params_to_chain
   public :: tdist_expected_growth, tdist_terminal_price_european, tdist_terminal_implied_vols

contains

   ! ---------------------------------------------------------------- special functions

   !> continued fraction of the incomplete beta function (modified Lentz)
   pure real(dp) function beta_fraction(a, b, x) result(h)
      real(dp), intent(in) :: a, b, x
      real(dp), parameter :: tiny_v = 1.0e-300_dp, eps = 1.0e-16_dp
      real(dp) :: c, d, del, aa, qab, qap, qam, m2
      integer :: m
      qab = a + b
      qap = a + 1.0_dp
      qam = a - 1.0_dp
      c = 1.0_dp
      d = 1.0_dp - qab*x/qap
      if (abs(d) < tiny_v) d = tiny_v
      d = 1.0_dp/d
      h = d
      do m = 1, 10000
         m2 = 2.0_dp*m
         aa = m*(b - m)*x/((qam + m2)*(a + m2))
         d = 1.0_dp + aa*d
         if (abs(d) < tiny_v) d = tiny_v
         c = 1.0_dp + aa/c
         if (abs(c) < tiny_v) c = tiny_v
         d = 1.0_dp/d
         h = h*d*c
         aa = -(a + m)*(qab + m)*x/((a + m2)*(qap + m2))
         d = 1.0_dp + aa*d
         if (abs(d) < tiny_v) d = tiny_v
         c = 1.0_dp + aa/c
         if (abs(c) < tiny_v) c = tiny_v
         d = 1.0_dp/d
         del = d*c
         h = h*del
         if (abs(del - 1.0_dp) <= eps) exit
      end do
   end function beta_fraction

   !> regularized incomplete beta function I_x(a, b) (scipy.special.betainc)
   elemental real(dp) function betainc(a, b, x) result(ix)
      real(dp), intent(in) :: a, b, x
      real(dp) :: lbt
      if (x <= 0.0_dp) then
         ix = 0.0_dp
         return
      else if (x >= 1.0_dp) then
         ix = 1.0_dp
         return
      end if
      lbt = log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a*log(x) + b*log1p_(-x)
      if (x < (a + 1.0_dp)/(a + b + 2.0_dp)) then
         ix = exp(lbt)*beta_fraction(a, b, x)/a
      else
         ix = 1.0_dp - exp(lbt)*beta_fraction(b, a, 1.0_dp - x)/b
      end if
   contains
      pure real(dp) function log1p_(y)
         real(dp), intent(in) :: y
         real(dp) :: u
         u = 1.0_dp + y
         if (u == 1.0_dp) then
            log1p_ = y
         else
            log1p_ = log(u)*y/(u - 1.0_dp)
         end if
      end function log1p_
   end function betainc

   ! ---------------------------------------------------------------- distribution

   !> scale upsilon = vol sqrt(ttm (nu - 2) / nu) giving variance vol^2 ttm
   real(dp) function compute_upsilon(vol, ttm, nu) result(u)
      real(dp), intent(in) :: vol, ttm, nu
      if (nu <= 2.0_dp) error stop 'tdist: nu must be > 2.0'
      u = vol*sqrt(ttm*(nu - 2.0_dp)/nu)
   end function compute_upsilon

   !> density with location mu ttm, scale upsilon and nu degrees of freedom
   real(dp) function pdf_tdist(x, mu, vol, nu, ttm) result(f)
      real(dp), intent(in) :: x, mu, vol, nu, ttm
      real(dp) :: upsilon, z, c
      upsilon = compute_upsilon(vol, ttm, nu)
      z = (x - mu*ttm)/upsilon
      c = (1.0_dp/sqrt(pi*nu))*exp(log_gamma(0.5_dp*(nu + 1.0_dp)) - log_gamma(0.5_dp*nu))/upsilon
      f = c*(1.0_dp + z*z/nu)**(-0.5_dp*(nu + 1.0_dp))
   end function pdf_tdist

   !> cumulative distribution of the location-scale t law
   real(dp) function cdf_tdist(x, mu, vol, nu, ttm) result(cdf)
      real(dp), intent(in) :: x, mu, vol, nu, ttm
      real(dp) :: upsilon, z
      upsilon = compute_upsilon(vol, ttm, nu)
      z = (x - mu*ttm)/upsilon
      cdf = 0.5_dp*(1.0_dp + sign_(z)*(1.0_dp - betainc(nu/2.0_dp, 0.5_dp, nu/(z*z + nu))))
   end function cdf_tdist

   pure real(dp) function sign_(z)
      real(dp), intent(in) :: z
      if (z > 0.0_dp) then
         sign_ = 1.0_dp
      else if (z < 0.0_dp) then
         sign_ = -1.0_dp
      else
         sign_ = 0.0_dp
      end if
   end function sign_

   !> cumulative expected value h = int_{-inf}^x u f(u) du
   real(dp) function cum_mean_tdist(x, mu, vol, nu, ttm) result(h)
      real(dp), intent(in) :: x, mu, vol, nu, ttm
      real(dp) :: upsilon, z, norm
      upsilon = compute_upsilon(vol, ttm, nu)
      z = (x - mu*ttm)/upsilon
      norm = exp(log_gamma(0.5_dp*(1.0_dp + nu)) - log_gamma(0.5_dp*nu))*sqrt(nu/pi)/(1.0_dp - nu)
      h = mu*cdf_tdist(x, mu, vol, nu, ttm) + upsilon*norm*(1.0_dp + z*z/nu)**(-0.5_dp*(nu - 1.0_dp))
   end function cum_mean_tdist

   !> martingale residual of the floored law at drift mu
   real(dp) function drift_residual(mu, rf_return, vol, nu, ttm) result(r)
      real(dp), intent(in) :: mu, rf_return, vol, nu, ttm
      real(dp) :: x_star, default_prob, truncated_mean
      x_star = -(1.0_dp + ttm*mu)
      default_prob = cdf_tdist(x_star, 0.0_dp, vol, nu, ttm)
      truncated_mean = cum_mean_tdist(x_star, 0.0_dp, vol, nu, ttm)
      r = mu*ttm*(1.0_dp - default_prob) - default_prob - truncated_mean - rf_return
   end function drift_residual

   !> risk-neutral drift: expected floored growth equals exp(rf ttm) (imply_drift_tdist)
   real(dp) function imply_drift_tdist(rf_rate, vol, nu, ttm) result(mu)
      real(dp), intent(in) :: rf_rate, vol, nu, ttm
      real(dp) :: rf_return, a, b, fa, fb, c, fc, step, s
      integer :: it
      rf_return = exp(rf_rate*ttm) - 1.0_dp
      ! the residual increases in mu; bracket the root around the start rf_rate
      step = max(0.05_dp, abs(rf_rate))
      a = rf_rate - step
      b = rf_rate + step
      fa = drift_residual(a, rf_return, vol, nu, ttm)
      fb = drift_residual(b, rf_return, vol, nu, ttm)
      do it = 1, 200
         if (fa*fb <= 0.0_dp) exit
         if (abs(fa) < abs(fb)) then
            a = a - (b - a)
            fa = drift_residual(a, rf_return, vol, nu, ttm)
         else
            b = b + (b - a)
            fb = drift_residual(b, rf_return, vol, nu, ttm)
         end if
      end do
      if (fa*fb > 0.0_dp) error stop 'imply_drift_tdist: no root bracketed'
      ! Illinois-modified regula falsi with bisection fallback, to machine precision
      s = 0.0_dp
      do it = 1, 300
         if (fb /= fa) then
            c = b - fb*(b - a)/(fb - fa)
         else
            c = 0.5_dp*(a + b)
         end if
         if (.not. (c > min(a, b) .and. c < max(a, b))) c = 0.5_dp*(a + b)
         fc = drift_residual(c, rf_return, vol, nu, ttm)
         if (fc == 0.0_dp) then
            a = c; b = c
            exit
         end if
         if (fc*fb < 0.0_dp) then
            a = b; fa = fb
         else
            fa = 0.5_dp*fa
         end if
         b = c; fb = fc
         if (abs(b - a) <= 4.0_dp*epsilon(1.0_dp)*max(1.0_dp, abs(b))) exit
      end do
      mu = b
      if (abs(fa) < abs(fb)) mu = a
   end function imply_drift_tdist

   real(dp) function compute_default_prob_tdist(ttm, vol, nu, rf_rate) result(p)
      real(dp), intent(in) :: ttm, vol, nu
      real(dp), intent(in), optional :: rf_rate
      real(dp) :: r, mu
      r = 0.0_dp
      if (present(rf_rate)) r = rf_rate
      mu = imply_drift_tdist(r, vol, nu, ttm)
      p = cdf_tdist(-(1.0_dp + mu*ttm), 0.0_dp, vol, nu, ttm)
   end function compute_default_prob_tdist

   real(dp) function compute_forward_tdist(spot, ttm, vol, nu, rf_rate) result(forward)
      real(dp), intent(in) :: spot, ttm, vol, nu
      real(dp), intent(in), optional :: rf_rate
      real(dp) :: r, mu, x_star
      r = 0.0_dp
      if (present(rf_rate)) r = rf_rate
      mu = imply_drift_tdist(r, vol, nu, ttm)
      x_star = -(1.0_dp + mu*ttm)
      forward = spot*((1.0_dp + mu*ttm)*(1.0_dp - cdf_tdist(x_star, 0.0_dp, vol, nu, ttm)) - &
                      cum_mean_tdist(x_star, 0.0_dp, vol, nu, ttm))
   end function compute_forward_tdist

   ! ---------------------------------------------------------------- pricing

   !> discounted call or put on the floored t law. The drift is risk_neutral_mu if given,
   !> else implied from rf_rate (is_compute_risk_neutral_mu, default), else rf_rate.
   real(dp) function compute_vanilla_price_tdist(spot, strike, ttm, vol, nu, optiontype, rf_rate, &
                                                 is_compute_risk_neutral_mu, risk_neutral_mu) result(price)
      real(dp), intent(in) :: spot, strike, ttm, vol
      real(dp), intent(in), optional :: nu, rf_rate, risk_neutral_mu
      character(len=*), intent(in), optional :: optiontype
      logical, intent(in), optional :: is_compute_risk_neutral_mu
      real(dp) :: n_, r, mu, discfactor, spot_star, x_lower, y, c_y, h_y, c_1, h_1
      character(len=2) :: ot
      logical :: implied
      n_ = 4.5_dp
      if (present(nu)) n_ = nu
      r = 0.0_dp
      if (present(rf_rate)) r = rf_rate
      ot = 'C'
      if (present(optiontype)) ot = optiontype
      implied = .true.
      if (present(is_compute_risk_neutral_mu)) implied = is_compute_risk_neutral_mu
      discfactor = exp(-r*ttm)
      if (present(risk_neutral_mu)) then
         mu = risk_neutral_mu
      else if (implied) then
         mu = imply_drift_tdist(r, vol, n_, ttm)
      else
         mu = r
      end if
      spot_star = spot*(1.0_dp + mu*ttm)
      x_lower = -1.0_dp - mu*ttm
      y = strike/spot - (1.0_dp + mu*ttm)
      c_y = cdf_tdist(y, 0.0_dp, vol, n_, ttm)
      h_y = cum_mean_tdist(y, 0.0_dp, vol, n_, ttm)
      select case (trim(ot))
      case ('C', 'IC')
         price = -spot*h_y + (spot_star - strike)*(1.0_dp - c_y)
      case ('P', 'IP')
         c_1 = cdf_tdist(x_lower, 0.0_dp, vol, n_, ttm)
         h_1 = cum_mean_tdist(x_lower, 0.0_dp, vol, n_, ttm)
         price = (strike - spot_star)*(c_y - c_1) - spot*(h_y - h_1) + strike*c_1
      case default
         error stop 'compute_vanilla_price_tdist: optiontype not implemented'
      end select
      price = discfactor*price
   end function compute_vanilla_price_tdist

   !> t-vol implying given_price by bisection on [0.05, 10] (infer_implied_vol_tdist)
   real(dp) function infer_implied_vol_tdist(spot, ttm, strike, given_price, rf_rate, optiontype, nu, tol, &
                                             is_bounds_to_nan) result(v1)
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      real(dp), intent(in) :: spot, ttm, strike, given_price
      real(dp), intent(in), optional :: rf_rate, nu, tol
      character(len=*), intent(in), optional :: optiontype
      logical, intent(in), optional :: is_bounds_to_nan
      real(dp) :: r, n_, tl, x1, x2, f, fmid, rtb, dx, xmid
      character(len=2) :: ot
      integer :: j
      r = 0.0_dp; n_ = 4.5_dp; tl = 1e-12_dp; ot = 'C'
      if (present(rf_rate)) r = rf_rate
      if (present(nu)) n_ = nu
      if (present(tol)) tl = tol
      if (present(optiontype)) ot = optiontype
      x1 = 0.05_dp; x2 = 10.0_dp
      f = compute_vanilla_price_tdist(spot, strike, ttm, x1, n_, ot, r) - given_price
      fmid = compute_vanilla_price_tdist(spot, strike, ttm, x2, n_, ot, r) - given_price
      if (f*fmid < 0.0_dp) then
         if (f < 0.0_dp) then
            rtb = x1; dx = x2 - x1
         else
            rtb = x2; dx = x1 - x2
         end if
         xmid = rtb
         do j = 1, 100
            dx = 0.5_dp*dx
            xmid = rtb + dx
            fmid = compute_vanilla_price_tdist(spot, strike, ttm, xmid, n_, ot, r) - given_price
            if (fmid <= 0.0_dp) rtb = xmid
            if (abs(fmid) < tl) exit
         end do
         v1 = xmid
      else
         if (f < 0.0_dp) then
            v1 = x1
         else
            v1 = x2
         end if
      end if
      if (present(is_bounds_to_nan)) then
         if (is_bounds_to_nan .and. (abs(v1 - x1) < tl .or. abs(v1 - x2) < tl)) v1 = ieee_value(1.0_dp, ieee_quiet_nan)
      end if
   end function infer_implied_vol_tdist

   function infer_tdist_implied_vols_from_model_slice_prices(ttm, spot, strikes, optiontypes, model_prices, &
                                                             rf_rate, nu) result(vols)
      real(dp), intent(in) :: ttm, spot, strikes(:), model_prices(:), rf_rate, nu
      character(len=*), intent(in) :: optiontypes(:)
      real(dp) :: vols(size(strikes))
      integer :: i
      do i = 1, size(strikes)
         vols(i) = infer_implied_vol_tdist(spot, ttm, strikes(i), model_prices(i), rf_rate, optiontypes(i), nu)
      end do
   end function infer_tdist_implied_vols_from_model_slice_prices

   !> chain prices with a fixed drift: spot = forward x discount, rate from the discount
   function tdist_vanilla_chain_pricer(vol, nu, drift, chain) result(prices)
      real(dp), intent(in) :: vol, nu, drift
      type(option_chain_t), intent(in) :: chain
      type(vec_t), allocatable :: prices(:)
      real(dp) :: rate
      integer :: i, k
      allocate (prices(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         rate = -log(chain%discfactors(i))/chain%ttms(i)
         allocate (prices(i)%v(size(chain%strikes_ttms(i)%v)))
         do k = 1, size(prices(i)%v)
            prices(i)%v(k) = compute_vanilla_price_tdist(chain%forwards(i)*chain%discfactors(i), chain%strikes_ttms(i)%v(k), &
                                                         chain%ttms(i), vol, nu, chain%optiontypes_ttms(i)%v(k), rate, &
                                                         risk_neutral_mu=drift)
         end do
      end do
   end function tdist_vanilla_chain_pricer

   !> TdistPricer.price_chain
   function tdist_price_chain(chain, params) result(prices)
      type(option_chain_t), intent(in) :: chain
      type(tdist_params_t), intent(in) :: params
      type(vec_t), allocatable :: prices(:)
      prices = tdist_vanilla_chain_pricer(params%vol, params%nu, params%drift, chain)
   end function tdist_price_chain

   !> Black implied vols of the model prices
   function tdist_compute_model_ivols_for_chain(chain, params) result(ivols)
      type(option_chain_t), intent(in) :: chain
      type(tdist_params_t), intent(in) :: params
      type(vec_t), allocatable :: ivols(:)
      ivols = chain%compute_model_ivols_from_chain_data(tdist_price_chain(chain, params))
   end function tdist_compute_model_ivols_for_chain

   ! ---------------------------------------------------------------- calibration

   type(tdist_params_t) function parse_params(x, rf_rate, ttm) result(p)
      real(dp), intent(in) :: x(:), rf_rate, ttm
      p%vol = x(1)
      p%nu = x(2)
      p%ttm = ttm
      p%drift = imply_drift_tdist(rf_rate, x(1), x(2), ttm)
   end function parse_params

   function tdist_objective_f(self, x) result(loss)
      class(tdist_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: loss
      real(dp), allocatable :: resid(:)
      self%n_evals = self%n_evals + 1
      resid = self%weights*(flatten(tdist_compute_model_ivols_for_chain(self%chain, &
                                    parse_params(x, self%rf_rate, self%ttm))) - self%market_vols)**2
      loss = sum(resid, mask=is_finite(resid))   ! numpy.nansum
   end function tdist_objective_f

   !> fit (vol, nu) of one slice to vega-weighted mid IVs by SLSQP (ftol 1e-10, 500 iterations);
   !> the drift follows from the martingale condition. istat: SLSQP exit mode (0 on success)
   function tdist_calibrate_model_params_to_chain_slice(chain, params0, is_vega_weighted, is_unit_ttm_vega, &
                                                        verbose, istat) result(fitted)
      type(option_chain_t), intent(in) :: chain
      type(tdist_params_t), intent(in), optional :: params0
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, verbose
      integer, intent(out), optional :: istat
      type(tdist_params_t) :: fitted
      type(tdist_objective_t), target :: obj
      type(vec_t), allocatable :: vegas(:)
      real(dp) :: x(2), lb(2), ub(2)
      logical :: vw, uv
      integer :: ist
      if (size(chain%ttms) > 1) error stop 'tdist: cannot calibrate to multiple slices'
      vw = .true.; uv = .false.
      if (present(is_vega_weighted)) vw = is_vega_weighted
      if (present(is_unit_ttm_vega)) uv = is_unit_ttm_vega
      if (present(params0)) then
         x = [params0%vol, params0%nu]
      else
         x = [0.2_dp, 3.0_dp]
      end if
      lb = [0.05_dp, 2.01_dp]
      ub = [10.0_dp, 20.0_dp]
      obj%chain = chain
      obj%ttm = chain%ttms(1)
      obj%rf_rate = chain%discount_rates(1)
      obj%market_vols = flatten(chain%get_mid_vols())
      if (vw) then
         vegas = chain%get_chain_vegas(uv)
         vegas(1)%v = vegas(1)%v/sum(vegas(1)%v)
         obj%weights = flatten(vegas)
      else
         allocate (obj%weights(size(obj%market_vols)))
         obj%weights = 1.0_dp
      end if
      call minimize_slsqp(obj, x, lb, ub, ist, acc=1e-10_dp, max_iter=500, verbose=verbose)
      if (present(istat)) then
         istat = ist
      else if (ist /= 0) then
         write (*, '(a,i0)') 'warning: t-distribution calibration: SLSQP exit mode ', ist
      end if
      fitted = parse_params(x, obj%rf_rate, obj%ttm)
   end function tdist_calibrate_model_params_to_chain_slice

   !> per-slice fits, each started from the previous one
   function tdist_calibrate_model_params_to_chain(chain, is_vega_weighted, is_unit_ttm_vega, verbose) result(fits)
      type(option_chain_t), intent(in) :: chain
      logical, intent(in), optional :: is_vega_weighted, is_unit_ttm_vega, verbose
      type(tdist_params_t), allocatable :: fits(:)
      integer :: i
      allocate (fits(size(chain%ttms)))
      do i = 1, size(chain%ttms)
         if (i == 1) then
            fits(i) = tdist_calibrate_model_params_to_chain_slice(chain%get_slices_as_chain([i]), &
                         is_vega_weighted=is_vega_weighted, is_unit_ttm_vega=is_unit_ttm_vega, verbose=verbose)
         else
            fits(i) = tdist_calibrate_model_params_to_chain_slice(chain%get_slices_as_chain([i]), fits(i - 1), &
                         is_vega_weighted, is_unit_ttm_vega, verbose)
         end if
      end do
   end function tdist_calibrate_model_params_to_chain

   ! ---------------------------------------------------------------- terminal model

   subroutine validate_terminal(params)
      type(tdist_params_t), intent(in) :: params
      if (.not. (is_finite(params%drift) .and. is_finite(params%vol) .and. is_finite(params%nu) .and. &
                 is_finite(params%ttm))) error stop 'tdist: parameters must be finite real scalars'
      if (params%vol <= 0.0_dp) error stop 'tdist: vol must be positive'
      if (params%nu <= 2.0_dp) error stop 'tdist: nu must be greater than 2'
      if (params%ttm <= 0.0_dp) error stop 'tdist: ttm must be positive'
   end subroutine validate_terminal

   !> expected terminal growth before discounting
   real(dp) function tdist_expected_growth(params) result(g)
      type(tdist_params_t), intent(in) :: params
      real(dp) :: boundary
      call validate_terminal(params)
      boundary = -(1.0_dp + params%drift*params%ttm)
      g = (1.0_dp + params%drift*params%ttm)*(1.0_dp - cdf_tdist(boundary, 0.0_dp, params%vol, params%nu, params%ttm)) &
          - cum_mean_tdist(boundary, 0.0_dp, params%vol, params%nu, params%ttm)
      if (.not. is_finite(g) .or. g <= 0.0_dp) error stop 'tdist: params imply an invalid expected terminal growth factor'
   end function tdist_expected_growth

   !> one-slice chain check of TdistTerminalModel: exact maturity, C/P only and
   !> |log(discount x expected growth)| <= 5e-10
   subroutine check_terminal_slice(params, chain)
      type(tdist_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      real(dp) :: discounted
      if (size(chain%ttms) /= 1) error stop 'tdist terminal model: one slice required'
      if (chain%ttms(1) /= params%ttm) error stop 'tdist terminal model: slice ttm must exactly match params%ttm'
      if (any(chain%optiontypes_ttms(1)%v /= 'C' .and. chain%optiontypes_ttms(1)%v /= 'P')) &
         error stop 'tdist terminal model supports C/P only; inverse IC/IP settlement is not implemented'
      discounted = chain%discfactors(1)*tdist_expected_growth(params)
      if (.not. is_finite(discounted) .or. discounted <= 0.0_dp) &
         error stop 'tdist terminal model: discount rate implies invalid discounted growth'
      if (abs(log(discounted)) > 5.0e-10_dp) &
         error stop 'tdist terminal model: discount rate is inconsistent with the bound drift'
   end subroutine check_terminal_slice

   !> TdistTerminalModel.price_european on a one-slice chain
   function tdist_terminal_price_european(params, chain) result(prices)
      type(tdist_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      real(dp), allocatable :: prices(:)
      type(vec_t), allocatable :: p(:)
      call check_terminal_slice(params, chain)
      p = tdist_price_chain(chain, params)
      prices = p(1)%v
   end function tdist_terminal_price_european

   !> TdistTerminalModel.implied_vols on a one-slice chain
   function tdist_terminal_implied_vols(params, chain) result(vols)
      type(tdist_params_t), intent(in) :: params
      type(option_chain_t), intent(in) :: chain
      real(dp), allocatable :: vols(:)
      type(vec_t), allocatable :: v(:)
      call check_terminal_slice(params, chain)
      v = tdist_compute_model_ivols_for_chain(chain, params)
      vols = v(1)%v
   end function tdist_terminal_implied_vols

end module svm_tdist
