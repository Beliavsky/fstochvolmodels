!> Rate option chains and the chain-level factor HJM pricers:
!>
!> * SwOptionChain (swaption cube: tenor x expiry x strike of absolute normal vols) and
!>   FutOptionChain (options on rate futures) of data/option_chain.py, with their reductions,
!>   mid and ATM vols, normal vegas (vanilla_option_pricers), model-price inversion and
!>   open-interest filtering;
!> * RateLogSVPricer.price_chain and RateFutLogSVPricer.price_chain on those chains;
!> * the Monte Carlo helpers of pricers/factor_hjm/rate_logsv_pricer.py that raise in Python as
!>   written, translated with the evident fix, each noted at the routine:
!>   simulate_logsv_swap_approx_terminal (missing swap tenor), calculate_swap_rate(_terminal) and
!>   rate_compute_mc_vars_payoff (missing swap schedule), rate_simulate_x_vol_terminal and
!>   rate_logsv_mc_chain_pricer (stale simulate_logsv_x_vol call), simulate_logsv_futures_MF2
!>   (misordered futures_conv_adj and calc_futures_rate arguments; Eurodollar settlement).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_rate_chains
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: vec_t, interp1, set_time_grid, nanmean, nanstd, argsort
   use svm_random, only: rng_t
   use svm_rate_core, only: normal_ivols_slice, curve_swap_rate, default_swap_term_structure, pw_const, rate_bracket, &
                            hw_bond, hw_annuity, hw_swap_rate
   use svm_factor_hjm, only: hjm_basis_t, mf_rate_logsv_params_t, rate_logsv_params_t
   use svm_rate_logsv, only: logsv_chain_de_pricer_swap, logsv_chain_de_pricer_futures, simulate_logsv_x_vol, &
                             futures_conv_adj_dense, calc_futures_rate, RATE_ORDER_FIRST, RATE_ORDER_ZERO, SETTLE_EURODOLLAR
   implicit none
   private

   integer, parameter :: idlen = 16

   !> SwOptionChain: strikes, bid and ask vols indexed (tenor, expiry)
   type, public :: sw_option_chain_t
      character(len=8) :: ccy = 'USD'
      real(dp), allocatable :: ttms(:), tenors(:), forwards(:, :)
      character(len=idlen), allocatable :: ttms_ids(:), tenors_ids(:)
      type(vec_t), allocatable :: strikes(:, :), bid_ivs(:, :), ask_ivs(:, :)
      character(len=32) :: ticker = ''
   contains
      procedure :: reduce_strikes => sw_reduce_strikes
      procedure :: reduce_ttms => sw_reduce_ttms
      procedure :: reduce_tenors => sw_reduce_tenors
      procedure :: atm_vols => sw_atm_vols
      procedure :: mid_vols => sw_mid_vols
      procedure :: vegas => sw_vegas
      procedure :: model_ivols => sw_model_ivols
      procedure :: slices_as_chain => sw_slices_as_chain
   end type sw_option_chain_t

   !> FutOptionChain: one strike slice per futures expiry (call quotes)
   type, public :: fut_option_chain_t
      character(len=8) :: ccy = 'USD'
      real(dp), allocatable :: ttms(:), forwards(:)
      character(len=idlen), allocatable :: ttms_ids(:)
      type(vec_t), allocatable :: strikes(:), ivs_call(:), ivs_put(:)
      type(vec_t), allocatable :: call_oi(:), put_oi(:), call_vol(:), put_vol(:)
      character(len=32) :: ticker = ''
   contains
      procedure :: filter_by_oi => fut_filter_by_oi
      procedure :: mid_vols => fut_mid_vols
      procedure :: vegas => fut_vegas
      procedure :: reduce_ttms => fut_reduce_ttms
   end type fut_option_chain_t

   public :: new_sw_option_chain, create_swaption_chain_mf, new_fut_option_chain, normal_slice_vegas
   public :: remap_to_inc_delta, remap_to_pc_delta
   public :: rate_logsv_price_chain, rate_fut_logsv_price_chain, rate_logsv_model_mc_price_chain
   public :: simulate_logsv_swap_approx_terminal, compute_mcapprox_payoff, calculate_swap_rate_terminal, calculate_swap_rate
   public :: rate_compute_mc_vars_payoff, rate_simulate_x_vol_terminal, rate_logsv_mc_chain_pricer, simulate_logsv_futures_mf2

contains

   ! ---------------------------------------------------------------- swaption cube

   !> validated SwOptionChain
   function new_sw_option_chain(ccy, ttms, tenors, ttms_ids, tenors_ids, forwards, strikes, bid_ivs, ask_ivs, ticker) &
      result(c)
      character(len=*), intent(in) :: ccy
      real(dp), intent(in) :: ttms(:), tenors(:), forwards(:, :)
      character(len=*), intent(in) :: ttms_ids(:), tenors_ids(:)
      type(vec_t), intent(in) :: strikes(:, :), bid_ivs(:, :), ask_ivs(:, :)
      character(len=*), intent(in), optional :: ticker
      type(sw_option_chain_t) :: c
      integer :: i, j, n
      if (size(ttms) /= size(ttms_ids) .or. size(tenors) /= size(tenors_ids)) error stop 'SwOptionChain: id counts'
      if (any(ttms < 0.0_dp) .or. any(tenors < 0.0_dp)) error stop 'SwOptionChain: negative expiry or tenor'
      if (size(ttms) > 1) then
         if (any(ttms(2:) < ttms(:size(ttms) - 1))) error stop 'SwOptionChain: expiries must be sorted'
      end if
      if (size(tenors) > 1) then
         if (any(tenors(2:) < tenors(:size(tenors) - 1))) error stop 'SwOptionChain: tenors must be sorted'
      end if
      if (size(strikes, 1) /= size(tenors) .or. size(strikes, 2) /= size(ttms) .or. any(shape(bid_ivs) /= shape(strikes)) &
          .or. any(shape(ask_ivs) /= shape(strikes)) .or. size(forwards, 1) /= size(tenors) .or. &
          size(forwards, 2) /= size(ttms)) error stop 'SwOptionChain: inconsistent cube shapes'
      n = size(strikes(1, 1)%v)
      do i = 1, size(tenors)
         do j = 1, size(ttms)
            if (size(strikes(i, j)%v) /= n .or. size(bid_ivs(i, j)%v) /= n .or. size(ask_ivs(i, j)%v) /= n) &
               error stop 'SwOptionChain: every slice needs the same number of strikes'
         end do
      end do
      c%ccy = ccy
      c%ttms = ttms
      c%tenors = tenors
      c%ttms_ids = ttms_ids
      c%tenors_ids = tenors_ids
      c%forwards = forwards
      c%strikes = strikes
      c%bid_ivs = bid_ivs
      c%ask_ivs = ask_ivs
      if (present(ticker)) c%ticker = ticker
   end function new_sw_option_chain

   !> rebase a cube on the curve swap rates of the default schedules (create_swaption_chain_MF)
   function create_swaption_chain_mf(ccy, tenors, tenors_ids, ttms, ttms_ids, forwards, strikes, ivs, ticker) result(c)
      character(len=*), intent(in) :: ccy, ticker
      real(dp), intent(in) :: tenors(:), ttms(:), forwards(:, :)
      character(len=*), intent(in) :: tenors_ids(:), ttms_ids(:)
      type(vec_t), intent(in) :: strikes(:, :), ivs(:, :)
      type(sw_option_chain_t) :: c
      type(vec_t), allocatable :: k(:, :)
      real(dp), allocatable :: f(:, :)
      real(dp) :: s
      integer :: i, j
      k = strikes
      f = forwards
      do i = 1, size(tenors)
         do j = 1, size(ttms)
            s = curve_swap_rate(ccy, ttms(j), default_swap_term_structure(ttms(j), tenors(i)))
            k(i, j)%v = k(i, j)%v - f(i, j) + s
            f(i, j) = s
         end do
      end do
      c = new_sw_option_chain(ccy, ttms, tenors, ttms_ids, tenors_ids, f, k, ivs, ivs, ticker)
   end function create_swaption_chain_mf

   !> keep nb_otms strikes on each side of the middle strike
   type(sw_option_chain_t) function sw_reduce_strikes(self, nb_otms) result(c)
      class(sw_option_chain_t), intent(in) :: self
      integer, intent(in) :: nb_otms
      integer :: nb, i, j, lo, hi
      nb = (size(self%strikes(1, 1)%v) - 1)/2
      if (nb_otms > nb) error stop 'number of strikes to reduce exceeds the number of otm strikes'
      lo = nb - nb_otms + 1
      hi = nb + nb_otms + 1
      c = self
      do i = 1, size(self%tenors)
         do j = 1, size(self%ttms)
            c%strikes(i, j)%v = self%strikes(i, j)%v(lo:hi)
            c%bid_ivs(i, j)%v = self%bid_ivs(i, j)%v(lo:hi)
            c%ask_ivs(i, j)%v = self%ask_ivs(i, j)%v(lo:hi)
         end do
      end do
   end function sw_reduce_strikes

   function select_ids(all_ids, ids) result(idx)
      character(len=*), intent(in) :: all_ids(:), ids(:)
      integer, allocatable :: idx(:)
      integer :: i
      do i = 1, size(ids)
         if (.not. any(all_ids == ids(i))) error stop 'ids not present in the chain'
      end do
      idx = pack([(i, i = 1, size(all_ids))], [(any(ids == all_ids(i)), i = 1, size(all_ids))])
   end function select_ids

   !> restrict the cube to the listed expiry ids (order of the cube)
   type(sw_option_chain_t) function sw_reduce_ttms(self, ids) result(c)
      class(sw_option_chain_t), intent(in) :: self
      character(len=*), intent(in) :: ids(:)
      integer, allocatable :: idx(:)
      idx = select_ids(self%ttms_ids, ids)
      c = new_sw_option_chain(self%ccy, self%ttms(idx), self%tenors, self%ttms_ids(idx), self%tenors_ids, &
                              self%forwards(:, idx), self%strikes(:, idx), self%bid_ivs(:, idx), self%ask_ivs(:, idx), &
                              trim(self%ticker))
   end function sw_reduce_ttms

   !> restrict the cube to the listed tenor ids
   type(sw_option_chain_t) function sw_reduce_tenors(self, ids) result(c)
      class(sw_option_chain_t), intent(in) :: self
      character(len=*), intent(in) :: ids(:)
      integer, allocatable :: idx(:)
      idx = select_ids(self%tenors_ids, ids)
      c = new_sw_option_chain(self%ccy, self%ttms, self%tenors(idx), self%ttms_ids, self%tenors_ids(idx), &
                              self%forwards(idx, :), self%strikes(idx, :), self%bid_ivs(idx, :), self%ask_ivs(idx, :), &
                              trim(self%ticker))
   end function sw_reduce_tenors

   !> sub-cube of the listed expiry ids (get_slices_as_chain)
   type(sw_option_chain_t) function sw_slices_as_chain(self, ids) result(c)
      class(sw_option_chain_t), intent(in) :: self
      character(len=*), intent(in) :: ids(:)
      integer, allocatable :: idx(:)
      integer :: i
      idx = pack([(i, i = 1, size(self%ttms_ids))], [(any(ids == self%ttms_ids(i)), i = 1, size(self%ttms_ids))])
      c = new_sw_option_chain(self%ccy, self%ttms(idx), self%tenors, self%ttms_ids(idx), self%tenors_ids, &
                              self%forwards(:, idx), self%strikes(:, idx), self%bid_ivs(:, idx), self%ask_ivs(:, idx), &
                              trim(self%ticker))
   end function sw_slices_as_chain

   !> mid absolute normal vols (tenor, expiry)
   function sw_mid_vols(self) result(v)
      class(sw_option_chain_t), intent(in) :: self
      type(vec_t), allocatable :: v(:, :)
      integer :: i, j
      allocate (v(size(self%tenors), size(self%ttms)))
      do i = 1, size(self%tenors)
         do j = 1, size(self%ttms)
            v(i, j)%v = 0.5_dp*(self%bid_ivs(i, j)%v + self%ask_ivs(i, j)%v)
         end do
      end do
   end function sw_mid_vols

   !> ATM vols interpolated at the forwards (tenor, expiry)
   function sw_atm_vols(self) result(a)
      class(sw_option_chain_t), intent(in) :: self
      real(dp), allocatable :: a(:, :)
      type(vec_t), allocatable :: mid(:, :)
      integer :: i, j
      mid = self%mid_vols()
      allocate (a(size(self%tenors), size(self%ttms)))
      do i = 1, size(self%tenors)
         do j = 1, size(self%ttms)
            a(i, j) = interp1(self%forwards(i, j), self%strikes(i, j)%v, mid(i, j)%v)
         end do
      end do
   end function sw_atm_vols

   !> normal vegas n(d) sqrt(T) at the mid vols (compute_normal_slice_vegas)
   pure function normal_slice_vegas(ttm, forward, strikes, vols) result(vg)
      real(dp), intent(in) :: ttm, forward, strikes(:), vols(:)
      real(dp) :: vg(size(strikes)), d(size(strikes))
      d = (forward - strikes)/(vols*sqrt(ttm))
      vg = 0.3989422804014327_dp*exp(-0.5_dp*d*d)*sqrt(ttm)
   end function normal_slice_vegas

   function sw_vegas(self, is_unit_ttm_vega) result(v)
      class(sw_option_chain_t), intent(in) :: self
      logical, intent(in), optional :: is_unit_ttm_vega
      type(vec_t), allocatable :: v(:, :), mid(:, :)
      real(dp) :: t
      integer :: i, j
      logical :: unit
      unit = .false.
      if (present(is_unit_ttm_vega)) unit = is_unit_ttm_vega
      mid = self%mid_vols()
      allocate (v(size(self%tenors), size(self%ttms)))
      do i = 1, size(self%tenors)
         do j = 1, size(self%ttms)
            t = merge(1.0_dp, self%ttms(j), unit)
            v(i, j)%v = normal_slice_vegas(t, self%forwards(i, j), self%strikes(i, j)%v, mid(i, j)%v)
         end do
      end do
   end function sw_vegas

   !> normal vols of annuity-normalized model prices (compute_model_ivols_from_chain_data)
   function sw_model_ivols(self, prices) result(v)
      class(sw_option_chain_t), intent(in) :: self
      type(vec_t), intent(in) :: prices(:, :)
      type(vec_t), allocatable :: v(:, :)
      character(len=1), allocatable :: types(:)
      integer :: i, j
      if (size(prices, 1) /= size(self%tenors) .or. size(prices, 2) /= size(self%ttms)) &
         error stop 'model_prices must have one entry per tenor and expiry'
      allocate (v(size(self%tenors), size(self%ttms)))
      do i = 1, size(self%tenors)
         do j = 1, size(self%ttms)
            if (size(prices(i, j)%v) /= size(self%strikes(i, j)%v) .or. .not. all(is_finite(prices(i, j)%v)) .or. &
                any(prices(i, j)%v < 0.0_dp)) error stop 'model prices must be finite, nonnegative and aligned with strikes'
            allocate (types(size(prices(i, j)%v)))
            types = 'C'
            v(i, j)%v = normal_ivols_slice(self%ttms(j), self%forwards(i, j), 1.0_dp, self%strikes(i, j)%v, types, prices(i, j)%v)
            deallocate (types)
         end do
      end do
   end function sw_model_ivols

   !> negate the delta labels (remap_to_inc_delta on the index of a vol series)
   pure function remap_to_inc_delta(deltas) result(r)
      real(dp), intent(in) :: deltas(:)
      real(dp) :: r(size(deltas))
      r = -deltas
   end function remap_to_inc_delta

   !> incremental delta grid to put-call deltas
   pure function remap_to_pc_delta(inc_grid) result(g)
      real(dp), intent(in) :: inc_grid(:)
      real(dp), allocatable :: g(:)
      g = [-pack(inc_grid, inc_grid < -0.5_dp) - 1.0_dp, -pack(inc_grid, inc_grid >= -0.5_dp)]
   end function remap_to_pc_delta

   ! ---------------------------------------------------------------- futures options

   function new_fut_option_chain(ccy, ttms, forwards, strikes, ttms_ids, ivs_call, ivs_put, ticker, call_oi, put_oi, &
                                 call_vol, put_vol) result(c)
      character(len=*), intent(in) :: ccy
      real(dp), intent(in) :: ttms(:), forwards(:)
      type(vec_t), intent(in) :: strikes(:), ivs_call(:), ivs_put(:)
      character(len=*), intent(in) :: ttms_ids(:)
      character(len=*), intent(in), optional :: ticker
      type(vec_t), intent(in), optional :: call_oi(:), put_oi(:), call_vol(:), put_vol(:)
      type(fut_option_chain_t) :: c
      integer :: j
      if (size(ttms) /= size(ttms_ids) .or. any(ttms < 0.0_dp) .or. size(forwards) /= size(ttms) .or. &
          size(ivs_call) /= size(ttms) .or. size(ivs_put) /= size(ttms) .or. size(strikes) /= size(ttms)) &
         error stop 'FutOptionChain: inconsistent shapes'
      if (size(ttms) > 1) then
         if (any(ttms(2:) < ttms(:size(ttms) - 1))) error stop 'FutOptionChain: expiries must be sorted'
      end if
      if (present(call_oi) .neqv. present(put_oi)) error stop 'FutOptionChain: call and put open interest go together'
      if (present(call_vol) .neqv. present(put_vol)) error stop 'FutOptionChain: call and put volumes go together'
      do j = 1, size(ttms)
         if (size(ivs_call(j)%v) /= size(strikes(j)%v) .or. size(ivs_put(j)%v) /= size(strikes(j)%v)) &
            error stop 'FutOptionChain: vols must align with strikes'
         if (present(call_oi)) then
            if (size(call_oi(j)%v) /= size(strikes(j)%v) .or. size(put_oi(j)%v) /= size(strikes(j)%v)) &
               error stop 'FutOptionChain: open interest must align with strikes'
         end if
         if (present(call_vol)) then
            if (size(call_vol(j)%v) /= size(strikes(j)%v) .or. size(put_vol(j)%v) /= size(strikes(j)%v)) &
               error stop 'FutOptionChain: volumes must align with strikes'
         end if
      end do
      c%ccy = ccy
      c%ttms = ttms
      c%forwards = forwards
      c%strikes = strikes
      c%ttms_ids = ttms_ids
      c%ivs_call = ivs_call
      c%ivs_put = ivs_put
      if (present(ticker)) c%ticker = ticker
      if (present(call_oi)) then
         c%call_oi = call_oi
         c%put_oi = put_oi
      end if
      if (present(call_vol)) then
         c%call_vol = call_vol
         c%put_vol = put_vol
      end if
   end function new_fut_option_chain

   !> keep the max_strikes most liquid strikes by call plus put open interest (ties keep the
   !> higher strike index, as numpy's argsort on distinct values)
   type(fut_option_chain_t) function fut_filter_by_oi(self, max_strikes, include_atm) result(c)
      class(fut_option_chain_t), intent(in) :: self
      integer, intent(in) :: max_strikes
      logical, intent(in) :: include_atm
      type(vec_t), allocatable :: k(:), ic(:), ip(:), co(:), po(:)
      integer, allocatable :: order(:), keep(:)
      real(dp), allocatable :: oi(:)
      integer :: j, mid, n, i
      if (.not. allocated(self%call_oi)) error stop 'call/put open interest cannot be None'
      mid = (size(self%strikes(1)%v) - 1)/2 + 1
      allocate (k(size(self%ttms)), ic(size(self%ttms)), ip(size(self%ttms)), co(size(self%ttms)), po(size(self%ttms)))
      do j = 1, size(self%ttms)
         oi = self%call_oi(j)%v + self%put_oi(j)%v
         order = argsort(oi)
         n = size(order)
         keep = order(max(1, n - max_strikes + 1):n)
         if (include_atm .and. .not. any(keep == mid)) error stop 'atm strike not found among the most liquid options'
         keep = [(i, i = 1, n)]
         keep = pack(keep, [(any(order(max(1, n - max_strikes + 1):n) == i), i = 1, n)])
         k(j)%v = self%strikes(j)%v(keep)
         ic(j)%v = self%ivs_call(j)%v(keep)
         ip(j)%v = self%ivs_put(j)%v(keep)
         co(j)%v = self%call_oi(j)%v(keep)
         po(j)%v = self%put_oi(j)%v(keep)
      end do
      c = new_fut_option_chain(self%ccy, self%ttms, self%forwards, k, self%ttms_ids, ic, ip, trim(self%ticker), co, po)
   end function fut_filter_by_oi

   function fut_mid_vols(self) result(v)
      class(fut_option_chain_t), intent(in) :: self
      type(vec_t), allocatable :: v(:)
      v = self%ivs_call
   end function fut_mid_vols

   function fut_vegas(self) result(v)
      class(fut_option_chain_t), intent(in) :: self
      type(vec_t), allocatable :: v(:)
      integer :: j
      allocate (v(size(self%ttms)))
      do j = 1, size(self%ttms)
         v(j)%v = normal_slice_vegas(self%ttms(j), self%forwards(j), self%strikes(j)%v, self%ivs_call(j)%v)
      end do
   end function fut_vegas

   type(fut_option_chain_t) function fut_reduce_ttms(self, ids) result(c)
      class(fut_option_chain_t), intent(in) :: self
      character(len=*), intent(in) :: ids(:)
      integer, allocatable :: idx(:)
      if (allocated(self%call_oi) .or. allocated(self%call_vol)) error stop 'reduce_ttms requires a chain without oi or volumes'
      idx = select_ids(self%ttms_ids, ids)
      c = new_fut_option_chain(self%ccy, self%ttms(idx), self%forwards(idx), self%strikes(idx), self%ttms_ids(idx), &
                               self%ivs_call(idx), self%ivs_put(idx), trim(self%ticker))
   end function fut_reduce_ttms

   ! ---------------------------------------------------------------- chain pricers

   !> RateLogSVPricer.price_chain: normal vols (per key-term tenor) of the expiry idx of the cube by
   !> the first-order expansion; prices on request
   subroutine rate_logsv_price_chain(chain, params, t_grid, idx, ivols, prices)
      type(sw_option_chain_t), intent(in) :: chain
      type(mf_rate_logsv_params_t), intent(inout) :: params
      real(dp), intent(in) :: t_grid(:)
      integer, intent(in) :: idx
      type(vec_t), allocatable, intent(out) :: ivols(:)
      type(vec_t), allocatable, intent(out), optional :: prices(:)
      type(vec_t), allocatable :: pr(:)
      call logsv_chain_de_pricer_swap(params, t_grid, chain%ttms(idx), chain%forwards(:, idx), chain%strikes(:, idx), pr, &
                                      ivols, order=RATE_ORDER_FIRST, stiff=.false.)
      if (present(prices)) call move_alloc(pr, prices)
   end subroutine rate_logsv_price_chain

   !> RateFutLogSVPricer.price_chain: normal vols of the futures options at expiry idx
   !> (first order and the stiff solver by default, as Python)
   subroutine rate_fut_logsv_price_chain(chain, params, t_grid, idx, ivols, prices, order, stiff)
      type(fut_option_chain_t), intent(in) :: chain
      type(mf_rate_logsv_params_t), intent(inout) :: params
      real(dp), intent(in) :: t_grid(:)
      integer, intent(in) :: idx
      real(dp), allocatable, intent(out) :: ivols(:)
      real(dp), allocatable, intent(out), optional :: prices(:)
      integer, intent(in), optional :: order
      logical, intent(in), optional :: stiff
      real(dp), allocatable :: pr(:)
      integer :: o
      logical :: s
      o = RATE_ORDER_FIRST
      if (present(order)) o = order
      s = .true.
      if (present(stiff)) s = stiff
      call logsv_chain_de_pricer_futures(params, t_grid, chain%ttms(idx), chain%forwards(idx), chain%strikes(idx)%v, pr, &
                                         ivols, order=o, stiff=s)
      if (present(prices)) call move_alloc(pr, prices)
   end subroutine rate_fut_logsv_price_chain

   !> RateLogSVPricer.model_mc_price_chain for the single-factor parameters: Monte Carlo prices of
   !> the swaptions of tenor index itenor at every expiry (risk-neutral exact dynamics; Python
   !> omits the a(t), b(t) term structures in this call)
   subroutine rate_logsv_model_mc_price_chain(chain, params, itenor, nb_path, prices, stds, seed)
      type(sw_option_chain_t), intent(in) :: chain
      type(rate_logsv_params_t), intent(in) :: params
      integer, intent(in) :: itenor, nb_path
      type(vec_t), allocatable, intent(out) :: prices(:), stds(:)
      integer, intent(in), optional :: seed
      character(len=1), allocatable :: types(:)
      allocate (types(size(chain%strikes(itenor, 1)%v)))
      types = 'C'
      call rate_logsv_mc_chain_pricer(params%sigma0, params%theta, params%kappa1, params%kappa2, params%alpha%ts, &
                                 params%alpha%xs(:, 1), params%b%xs(:, 1), params%beta%xs(:, 1), params%volvol%xs(:, 1), &
                                 chain%ttms, chain%strikes(itenor, :), types, chain%tenors(itenor), params%basis, &
                                 trim(chain%ccy), nb_path, prices, stds, seed=seed)
   end subroutine rate_logsv_model_mc_price_chain

   ! ---------------------------------------------------------------- Monte Carlo helpers

   subroutine skip_normals(rng, count)
      type(rng_t), intent(inout) :: rng
      integer(kind=8), intent(in) :: count
      integer(kind=8) :: i
      real(dp) :: z
      do i = 1, count
         z = rng%normal()
      end do
   end subroutine skip_normals

   !> state-independent swap rate of Proposition 3.2 at ttm (simulate_logsv_swap_approx_terminal);
   !> fix: Python builds the schedule without its tenor, here the swap runs tenor years. The term
   !> structures hold one value per knot of ts (pw_const without shift), as Python
   function simulate_logsv_swap_approx_terminal(ttm, sigma0, theta, kappa1, kappa2, ts, axs, betaxs, volvolxs, tenor, nb_path, &
                                                t0, s0, seed) result(s)
      real(dp), intent(in) :: ttm, sigma0, theta, kappa1, kappa2, ts(:), axs(:), betaxs(:), volvolxs(:), tenor
      integer, intent(in) :: nb_path
      real(dp), intent(in), optional :: t0, s0
      integer, intent(in), optional :: seed
      real(dp) :: s(nb_path)
      type(rng_t) :: rng0, rng1
      real(dp), allocatable :: grid_t(:), ts_sw(:), sig(:), logv(:), w0(:), w1(:), sw(:)
      real(dp) :: dt, tt0, a_t, beta_t, volvol_t, v2, ds_dx, dl
      integer :: nb_steps, step, p, sd
      tt0 = 0.0_dp
      if (present(t0)) tt0 = t0
      sd = 16
      if (present(seed)) sd = seed
      call set_time_grid(ttm, 360, nb_steps, dt, grid_t)
      grid_t = tt0 + grid_t
      call rng0%seed(sd)
      rng1 = rng0
      call skip_normals(rng1, int(nb_steps, 8)*int(nb_path, 8))
      sig = [(sigma0, p = 1, nb_path)]
      logv = log(sig)
      ts_sw = default_swap_term_structure(tt0 + ttm, tenor)
      if (present(s0)) then
         s = s0
      else
         sw = hw_swap_rate(0.0_dp, ts_sw, 0.0_dp, 0.0_dp)
         s = sw(1)
      end if
      allocate (w0(nb_path), w1(nb_path))
      do step = 1, nb_steps
         do p = 1, nb_path
            w0(p) = sqrt(dt)*rng0%normal()
         end do
         do p = 1, nb_path
            w1(p) = sqrt(dt)*rng1%normal()
         end do
         a_t = pw_const(ts, axs, grid_t(step), .false.)
         beta_t = pw_const(ts, betaxs, grid_t(step), .false.)
         volvol_t = pw_const(ts, volvolxs, grid_t(step), .false.)
         v2 = beta_t*beta_t + volvol_t*volvol_t
         sw = hw_swap_rate(grid_t(step), ts_sw, 0.0_dp, 0.0_dp)
         ds_dx = sw(2)
         dl = hw_annuity(grid_t(step), ts_sw, 0.0_dp, 0.0_dp, 1)/hw_annuity(grid_t(step), ts_sw, 0.0_dp, 0.0_dp, 0)
         s = s + ds_dx*a_t*sig*w0
         logv = logv + ((kappa1*theta/sig) - (kappa1 - kappa2*theta + 0.5_dp*v2) - kappa2*sig)*dt + beta_t*w0 + volvol_t*w1 + &
                a_t*beta_t*sig*dl*dt
         sig = exp(logv)
      end do
   end function simulate_logsv_swap_approx_terminal

   !> average payoffs of the approximate swap rate and their standard errors
   subroutine compute_mcapprox_payoff(s_mc, strikes, optiontypes, prices, stds)
      real(dp), intent(in) :: s_mc(:), strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(out) :: prices(:), stds(:)
      real(dp) :: sgn
      integer :: k
      if (size(prices) /= size(strikes) .or. size(stds) /= size(strikes)) error stop 'one price per strike required'
      do k = 1, size(strikes)
         sgn = merge(-1.0_dp, 1.0_dp, optiontypes(k) == 'P')
         prices(k) = nanmean(max(sgn*(s_mc - strikes(k)), 0.0_dp))
         stds(k) = nanstd(max(sgn*(s_mc - strikes(k)), 0.0_dp))/sqrt(real(size(s_mc), dp))
      end do
   end subroutine compute_mcapprox_payoff

   !> Hull-White swap rate, annuity and money-market numeraire at time t over simulated states
   !> (calculate_swap_rate; fix: the schedule is an argument)
   subroutine calculate_swap_rate(t, x0, y0, i0, ts_sw, s_mc, ann_mc, numer)
      real(dp), intent(in) :: t, x0(:), y0(:), i0(:), ts_sw(:)
      real(dp), intent(out) :: s_mc(:), ann_mc(:), numer(:)
      real(dp) :: v(0:4)
      integer :: p
      do p = 1, size(x0)
         v = hw_swap_rate(t, ts_sw, x0(p), y0(p))
         s_mc(p) = v(0)
         ann_mc(p) = hw_annuity(t, ts_sw, x0(p), y0(p), 0)
         numer(p) = 1.0_dp/hw_bond(0.0_dp, t, 0.0_dp, 0.0_dp, 0)*exp(i0(p))
      end do
   end subroutine calculate_swap_rate

   !> calculate_swap_rate_terminal (fix: the schedule is an argument)
   subroutine calculate_swap_rate_terminal(ttm, x0, y0, i0, ts_sw, s_mc, ann_mc, numer)
      real(dp), intent(in) :: ttm, x0(:), y0(:), i0(:), ts_sw(:)
      real(dp), intent(out) :: s_mc(:), ann_mc(:), numer(:)
      call calculate_swap_rate(ttm, x0, y0, i0, ts_sw, s_mc, ann_mc, numer)
   end subroutine calculate_swap_rate_terminal

   !> discounted Monte Carlo swaption payoffs per strike (rate_compute_mc_vars_payoff; fix: the
   !> schedule is an argument)
   subroutine rate_compute_mc_vars_payoff(ttm, x0, y0, i0, ts_sw, strikes, optiontypes, prices, stds, is_annuity_measure)
      real(dp), intent(in) :: ttm, x0(:), y0(:), i0(:), ts_sw(:), strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(out) :: prices(:), stds(:)
      logical, intent(in), optional :: is_annuity_measure
      real(dp) :: s_mc(size(x0)), ann(size(x0)), numer(size(x0)), pay(size(x0)), df, ann_crv, sgn
      integer :: k
      logical :: annuity
      annuity = .false.
      if (present(is_annuity_measure)) annuity = is_annuity_measure
      if (size(prices) /= size(strikes) .or. size(stds) /= size(strikes)) error stop 'one price per strike required'
      call calculate_swap_rate_terminal(ttm, x0, y0, i0, ts_sw, s_mc, ann, numer)
      df = hw_bond(0.0_dp, ttm, 0.0_dp, 0.0_dp, 0)
      ann_crv = hw_annuity(ttm, ts_sw, 0.0_dp, 0.0_dp, 0)
      do k = 1, size(strikes)
         sgn = merge(-1.0_dp, 1.0_dp, optiontypes(k) == 'P')
         if (annuity) then
            pay = max(sgn*(s_mc - strikes(k)), 0.0_dp)
            prices(k) = nanmean(pay)
            stds(k) = nanstd(pay)
         else
            pay = 1.0_dp/numer*ann*max(sgn*(s_mc - strikes(k)), 0.0_dp)
            prices(k) = nanmean(pay)/ann_crv/df
            stds(k) = nanstd(pay)/ann_crv/df
         end if
         stds(k) = stds(k)/sqrt(real(size(x0), dp))
      end do
   end subroutine rate_compute_mc_vars_payoff

   !> terminal states of the single-factor simulation (rate_simulate_x_vol_terminal; fix: the
   !> basis, swap schedule and currency are passed through instead of the stale lamda)
   subroutine rate_simulate_x_vol_terminal(ttm, x0, y0, i0, sigma0, theta, kappa1, kappa2, ts, axs, bxs, betaxs, volvolxs, &
                                            basis, ts_sw, ccy, nb_path, xt, yt, it, st, is_heston, is_annuity_measure, seed)
      real(dp), intent(in) :: ttm, x0(:), y0(:), i0(:), sigma0(:), theta, kappa1, kappa2, ts(:), axs(:), bxs(:), betaxs(:), &
                              volvolxs(:), ts_sw(:)
      type(hjm_basis_t), intent(in) :: basis
      character(len=*), intent(in) :: ccy
      integer, intent(in) :: nb_path
      real(dp), allocatable, intent(out) :: xt(:), yt(:), it(:), st(:)
      logical, intent(in), optional :: is_heston, is_annuity_measure
      integer, intent(in), optional :: seed
      real(dp), allocatable :: xo(:, :), yo(:, :), io(:, :), so(:, :)
      call simulate_logsv_x_vol([ttm], x0, y0, i0, sigma0, theta, kappa1, kappa2, ts, axs, bxs, betaxs, volvolxs, basis, &
                                ts_sw, ccy, nb_path, xo, yo, io, so, is_heston=is_heston, is_annuity_measure=is_annuity_measure, &
                                seed=seed)
      xt = xo(:, 1)
      yt = yo(:, 1)
      it = io(:, 1)
      st = so(:, 1)
   end subroutine rate_simulate_x_vol_terminal

   !> Monte Carlo swaption chain of one swap tenor (rate_logsv_mc_chain_pricer). The exact path
   !> simulates the single-factor Cheyette dynamics (one value per interval of ts) and values
   !> the payoffs with the Hull-White curve helpers, as Python; the approximate path simulates
   !> the state-independent swap rate (one value per knot of ts). Fixes: the basis, swap tenor
   !> and currency are explicit arguments
   subroutine rate_logsv_mc_chain_pricer(sigma0, theta, kappa1, kappa2, ts, axs, bxs, betaxs, volvolxs, ttms, strikes, &
                                    optiontypes, tenor, basis, ccy, nb_path, prices, stds, is_annuity_measure, &
                                    is_approx_dynamics, seed)
      real(dp), intent(in) :: sigma0, theta, kappa1, kappa2, ts(:), axs(:), bxs(:), betaxs(:), volvolxs(:), ttms(:), tenor
      type(vec_t), intent(in) :: strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      type(hjm_basis_t), intent(in) :: basis
      character(len=*), intent(in) :: ccy
      integer, intent(in) :: nb_path
      type(vec_t), allocatable, intent(out) :: prices(:), stds(:)
      logical, intent(in), optional :: is_annuity_measure, is_approx_dynamics
      integer, intent(in), optional :: seed
      real(dp), allocatable :: s(:), xt(:), yt(:), it(:), st(:), zero(:), sig(:), ts_sw(:)
      logical :: approx, annuity
      integer :: j, p
      approx = .false.
      if (present(is_approx_dynamics)) approx = is_approx_dynamics
      annuity = .false.
      if (present(is_annuity_measure)) annuity = is_annuity_measure
      allocate (prices(size(ttms)), stds(size(ttms)))
      zero = [(0.0_dp, p = 1, nb_path)]
      sig = [(sigma0, p = 1, nb_path)]
      do j = 1, size(ttms)
         allocate (prices(j)%v(size(strikes(j)%v)), stds(j)%v(size(strikes(j)%v)))
         if (approx) then
            s = simulate_logsv_swap_approx_terminal(ttms(j), sigma0, theta, kappa1, kappa2, ts, axs, betaxs, volvolxs, tenor, &
                                                    nb_path, seed=seed)
            call compute_mcapprox_payoff(s, strikes(j)%v, optiontypes, prices(j)%v, stds(j)%v)
         else
            ts_sw = default_swap_term_structure(ttms(j), tenor)
            call rate_simulate_x_vol_terminal(ttms(j), zero, zero, zero, sig, theta, kappa1, kappa2, ts, axs, bxs, betaxs, &
                                               volvolxs, basis, ts_sw, ccy, nb_path, xt, yt, it, st, &
                                               is_annuity_measure=annuity, seed=seed)
            call rate_compute_mc_vars_payoff(ttms(j), xt, yt, it, ts_sw, strikes(j)%v, optiontypes, prices(j)%v, stds(j)%v, annuity)
         end if
      end do
   end subroutine rate_logsv_mc_chain_pricer

   !> futures rates under Q^T with the convexity-adjusted dynamics (simulate_logsv_futures_MF2);
   !> fixes: the convexity coefficients and the initial futures rate use Eurodollar settlement with
   !> the arguments in their declared order. t_start must lie on the 720-steps-per-year grid
   !> (t_start = ttm)
   function simulate_logsv_futures_mf2(params, ttm, t_start, t_end, nb_path, f0, seed) result(f)
      type(mf_rate_logsv_params_t), intent(in) :: params
      real(dp), intent(in) :: ttm, t_start, t_end
      integer, intent(in) :: nb_path
      real(dp), intent(in), optional :: f0
      integer, intent(in), optional :: seed
      real(dp) :: f(nb_path)
      type(rng_t) :: rng0, rng1
      type(mf_rate_logsv_params_t) :: pw
      real(dp), allocatable :: grid_t(:), b1(:, :), b2(:, :), h1(:), h2(:), h0(:), a(:, :), eta(:, :), k0(:), k1(:), k2(:), &
                               be(:, :), vv(:), sig(:), logv(:), zeta(:), w0(:, :), w1(:), beta_t(:), a0_t(:), xz(:), yz(:)
      real(dp) :: dt, delta, fut0, ct, pt, p0, volvol_t, v2, a1_t, adj
      integer :: nb_steps, nf, sd, step, p, j, it
      nf = params%basis%nb_factors()
      sd = 16
      if (present(seed)) sd = seed
      call set_time_grid(ttm, 720, nb_steps, dt, grid_t)
      call rng0%seed(sd)
      rng1 = rng0
      call skip_normals(rng1, int(nb_steps, 8)*int(nb_path, 8)*int(nf, 8))
      sig = [(params%sigma0, p = 1, nb_path)]
      logv = log(sig)
      delta = t_end - t_start
      call futures_conv_adj_dense(t_start, params, 0.0_dp, delta, SETTLE_EURODOLLAR, RATE_ORDER_ZERO, grid_t, b1, b2, h1, h2, h0)
      if (present(f0)) then
         fut0 = f0
      else
         allocate (xz(nf), yz(params%basis%nb_aux_factors()))
         xz = 0.0_dp
         yz = 0.0_dp
         call calc_futures_rate(trim(params%ccy), params, xz, yz, params%sigma0, 0.0_dp, t_start, t_end, delta, &
                                SETTLE_EURODOLLAR, RATE_ORDER_FIRST, fut0, ct, pt, p0)
      end if
      zeta = [(log(fut0 + 1.0_dp/delta), p = 1, nb_path)]
      pw = params
      call pw%transform_qt_params(ttm, t_start, t_end, grid_t, a, eta, k0, k1, k2, be, vv)
      allocate (w0(nb_path, nf), w1(nb_path))
      f = fut0
      do step = 1, nb_steps
         do p = 1, nb_path
            do j = 1, nf
               w0(p, j) = sqrt(dt)*rng0%normal()
            end do
         end do
         do p = 1, nb_path
            w1(p) = sqrt(dt)*rng1%normal()
         end do
         it = rate_bracket(params%ts(2:), grid_t(step), .true.)
         beta_t = params%beta%xs(it, :)
         volvol_t = params%volvol%xs(it, 1)
         v2 = dot_product(beta_t, beta_t) + volvol_t*volvol_t
         a0_t = a(step, :) + beta_t*h1(step)
         a1_t = volvol_t*h1(step)
         adj = dot_product(beta_t, eta(step, :))
         zeta = zeta + (-dot_product(a0_t, eta(step, :)) - 0.5_dp*dot_product(a0_t, a0_t) - 0.5_dp*a1_t*a1_t)*sig*sig*dt + &
                sig*matmul(w0, a0_t) + sig*w1*a1_t
         logv = logv + ((params%kappa1*params%theta/sig) - (params%kappa1 - params%kappa2*params%theta + 0.5_dp*v2) - &
                        (params%kappa2 + adj)*sig)*dt + matmul(w0, beta_t) + volvol_t*w1
         sig = exp(logv)
         f = exp(zeta) - 1.0_dp/delta
      end do
   end function simulate_logsv_futures_mf2

end module svm_rate_chains
