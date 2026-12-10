!> Black-Scholes-Merton (forward / Black-76) and Bachelier vanilla analytics:
!> prices, deltas, vegas and implied volatilities.
!>
!> Replaces the vanilla-option-pricers package (also by Artur Sepp, MIT License)
!> that StochVolModels imports as ``vop``. Option type codes are
!> 'C' and 'P' for vanillas and 'IC' and 'IP' for inverse options, whose payoff
!> (S-K)^+/S, (K-S)^+/S is valued as the vanilla premium divided by the forward.
module svm_bsm
   use svm_kinds, only: dp, pi, sqrt2, nan, is_finite
   use svm_utils, only: ncdf_exact, npdf
   implicit none
   private

   public :: bsm_price, bsm_delta, bsm_vega, bsm_implied_vol
   public :: bsm_slice_prices, bsm_slice_vegas, bsm_slice_deltas, bsm_slice_implied_vols
   public :: bachelier_price, bachelier_vega, bachelier_implied_vol
   public :: is_call, is_inverse

contains

   pure logical function is_call(optiontype)
      character(len=*), intent(in) :: optiontype
      is_call = (trim(optiontype) == 'C' .or. trim(optiontype) == 'IC')
   end function is_call

   pure logical function is_inverse(optiontype)
      character(len=*), intent(in) :: optiontype
      is_inverse = (trim(optiontype) == 'IC' .or. trim(optiontype) == 'IP')
   end function is_inverse

   !> Black price of a European option on a forward
   pure elemental function bsm_price(forward, strike, ttm, vol, optiontype, discfactor) result(price)
      real(dp), intent(in) :: forward, strike, ttm, vol
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: price, sd, d1, d2, df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sd = vol*sqrt(ttm)
      if (sd <= 1e-300_dp) then
         if (is_call(optiontype)) then
            price = max(forward - strike, 0.0_dp)
         else
            price = max(strike - forward, 0.0_dp)
         end if
      else
         d1 = (log(forward/strike) + 0.5_dp*sd*sd)/sd
         d2 = d1 - sd
         if (is_call(optiontype)) then
            price = forward*ncdf_exact(d1) - strike*ncdf_exact(d2)
         else
            price = strike*ncdf_exact(-d2) - forward*ncdf_exact(-d1)
         end if
      end if
      if (is_inverse(optiontype)) price = price/forward
      price = df*price
   end function bsm_price

   !> forward delta of a Black option
   pure elemental function bsm_delta(forward, strike, ttm, vol, optiontype, discfactor) result(delta)
      real(dp), intent(in) :: forward, strike, ttm, vol
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: delta, sd, d1, df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sd = vol*sqrt(ttm)
      d1 = (log(forward/strike) + 0.5_dp*sd*sd)/sd
      if (is_call(optiontype)) then
         delta = df*ncdf_exact(d1)
      else
         delta = -df*ncdf_exact(-d1)
      end if
   end function bsm_delta

   !> Black vega dPrice/dvol
   pure elemental function bsm_vega(forward, strike, ttm, vol, discfactor) result(vega)
      real(dp), intent(in) :: forward, strike, ttm, vol
      real(dp), intent(in), optional :: discfactor
      real(dp) :: vega, sd, d1, df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sd = vol*sqrt(ttm)
      d1 = (log(forward/strike) + 0.5_dp*sd*sd)/sd
      vega = df*forward*npdf(d1)*sqrt(ttm)
   end function bsm_vega

   !> Black implied volatility from a (discounted) premium. Safeguarded Newton iterations
   !> on a bracket; returns NaN when the premium violates the no-arbitrage bounds.
   pure elemental function bsm_implied_vol(forward, strike, ttm, given_price, optiontype, discfactor, &
                                           tol, max_iter) result(vol)
      real(dp), intent(in) :: forward, strike, ttm, given_price
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor, tol
      integer, intent(in), optional :: max_iter
      real(dp) :: vol, df, price, lo, hi, intrinsic, upper, f, vega, tol_, step, vnew
      integer :: it, nit
      character(len=2) :: base
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      tol_ = 1e-14_dp
      if (present(tol)) tol_ = tol
      nit = 200
      if (present(max_iter)) nit = max_iter
      vol = nan()
      if (.not. is_finite(given_price) .or. ttm <= 0.0_dp) return
      ! work with an undiscounted vanilla premium
      price = given_price/df
      if (is_inverse(optiontype)) price = price*forward
      if (is_call(optiontype)) then
         base = 'C'
         intrinsic = max(forward - strike, 0.0_dp); upper = forward
      else
         base = 'P'
         intrinsic = max(strike - forward, 0.0_dp); upper = strike
      end if
      if (price <= intrinsic .or. price >= upper) return
      lo = 0.0_dp; hi = 1.0_dp
      do while (bsm_price(forward, strike, ttm, hi, base) < price)
         lo = hi
         hi = 2.0_dp*hi
         if (hi > 1e3_dp) return
      end do
      ! initial guess from the Brenner-Subrahmanyam approximation, clipped to the bracket
      vol = sqrt(2.0_dp*pi/ttm)*price/forward
      if (vol <= lo .or. vol >= hi) vol = 0.5_dp*(lo + hi)
      do it = 1, nit
         f = bsm_price(forward, strike, ttm, vol, base) - price
         if (abs(f) <= tol_*max(1.0_dp, price)) exit
         if (f > 0.0_dp) then
            hi = vol
         else
            lo = vol
         end if
         vega = bsm_vega(forward, strike, ttm, vol)
         if (vega > 0.0_dp) then
            step = f/vega
            vnew = vol - step
         else
            vnew = 0.5_dp*(lo + hi)
         end if
         if (vnew <= lo .or. vnew >= hi) vnew = 0.5_dp*(lo + hi)
         if (abs(vnew - vol) <= 1e-15_dp*max(1.0_dp, vol)) then
            vol = vnew
            exit
         end if
         vol = vnew
      end do
   end function bsm_implied_vol

   pure function bsm_slice_prices(ttm, forward, strikes, vols, optiontypes, discfactor) result(prices)
      real(dp), intent(in) :: ttm, forward, strikes(:), vols(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      real(dp) :: prices(size(strikes))
      real(dp) :: df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      prices = bsm_price(forward, strikes, ttm, vols, optiontypes, df)
   end function bsm_slice_prices

   pure function bsm_slice_vegas(ttm, forward, strikes, vols) result(vegas)
      real(dp), intent(in) :: ttm, forward, strikes(:), vols(:)
      real(dp) :: vegas(size(strikes))
      vegas = bsm_vega(forward, strikes, ttm, vols)
   end function bsm_slice_vegas

   pure function bsm_slice_deltas(ttm, forward, strikes, vols, optiontypes) result(deltas)
      real(dp), intent(in) :: ttm, forward, strikes(:), vols(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp) :: deltas(size(strikes))
      deltas = bsm_delta(forward, strikes, ttm, vols, optiontypes)
   end function bsm_slice_deltas

   pure function bsm_slice_implied_vols(ttm, forward, strikes, prices, optiontypes, discfactor) result(vols)
      real(dp), intent(in) :: ttm, forward, strikes(:), prices(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      real(dp) :: vols(size(strikes))
      real(dp) :: df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      vols = bsm_implied_vol(forward, strikes, ttm, prices, optiontypes, df)
   end function bsm_slice_implied_vols

   !> Bachelier (normal) price with absolute normal volatility
   pure elemental function bachelier_price(forward, strike, ttm, vol, optiontype, discfactor) result(price)
      real(dp), intent(in) :: forward, strike, ttm, vol
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: price, sd, d, df
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sd = vol*sqrt(ttm)
      if (sd <= 1e-300_dp) then
         if (is_call(optiontype)) then
            price = max(forward - strike, 0.0_dp)
         else
            price = max(strike - forward, 0.0_dp)
         end if
      else
         d = (forward - strike)/sd
         if (is_call(optiontype)) then
            price = (forward - strike)*ncdf_exact(d) + sd*npdf(d)
         else
            price = (strike - forward)*ncdf_exact(-d) + sd*npdf(d)
         end if
      end if
      price = df*price
   end function bachelier_price

   pure elemental function bachelier_vega(forward, strike, ttm, vol, discfactor) result(vega)
      real(dp), intent(in) :: forward, strike, ttm, vol
      real(dp), intent(in), optional :: discfactor
      real(dp) :: vega, df, sd
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      sd = vol*sqrt(ttm)
      vega = df*sqrt(ttm)*npdf((forward - strike)/sd)
   end function bachelier_vega

   !> Bachelier implied normal volatility by bisection
   pure elemental function bachelier_implied_vol(forward, strike, ttm, given_price, optiontype, discfactor) result(vol)
      real(dp), intent(in) :: forward, strike, ttm, given_price
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: vol, df, price, lo, hi, intrinsic
      integer :: it
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      vol = nan()
      price = given_price/df
      if (is_call(optiontype)) then
         intrinsic = max(forward - strike, 0.0_dp)
      else
         intrinsic = max(strike - forward, 0.0_dp)
      end if
      if (.not. is_finite(price) .or. price <= intrinsic) return
      lo = 0.0_dp; hi = max(1e-4_dp, abs(forward))
      do while (bachelier_price(forward, strike, ttm, hi, optiontype) < price)
         lo = hi; hi = 2.0_dp*hi
         if (hi > 1e12_dp) return
      end do
      do it = 1, 200
         vol = 0.5_dp*(lo + hi)
         if (bachelier_price(forward, strike, ttm, vol, optiontype) > price) then
            hi = vol
         else
            lo = vol
         end if
         if (hi - lo <= 1e-15_dp*max(1.0_dp, hi)) exit
      end do
      vol = 0.5_dp*(lo + hi)
   end function bachelier_implied_vol

end module svm_bsm
