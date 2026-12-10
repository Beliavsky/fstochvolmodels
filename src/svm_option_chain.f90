!> Option chain container: maturities, forwards, discount factors, and per-slice
!> strikes, option types and bid/ask/mid implied volatilities.
!>
!> Translates the OptionChain dataclass of stochvolmodels/data/option_chain.py and
!> compute_var_swap_strike of stochvolmodels/utils/var_swap_pricer.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_option_chain
   use svm_kinds, only: dp, nan, is_finite
   use svm_utils, only: vec_t, cvec_t, interp1, argsort, flatten, union_sorted
   use svm_bsm, only: bsm_slice_vegas, bsm_slice_deltas, bsm_slice_prices, bsm_slice_implied_vols
   implicit none
   private

   type, public :: option_chain_t
      real(dp), allocatable :: ttms(:)
      real(dp), allocatable :: forwards(:)
      real(dp), allocatable :: discfactors(:)
      real(dp), allocatable :: discount_rates(:)
      type(vec_t), allocatable :: strikes_ttms(:)
      type(cvec_t), allocatable :: optiontypes_ttms(:)
      type(vec_t), allocatable :: bid_ivs(:)
      type(vec_t), allocatable :: ask_ivs(:)
      type(vec_t), allocatable :: mid_ivs(:)
      character(len=16), allocatable :: ids(:)
      character(len=32) :: ticker = ''
   contains
      procedure :: n_slices => chain_n_slices
      procedure :: n_quotes => chain_n_quotes
      procedure :: get_mid_vols => chain_get_mid_vols
      procedure :: has_quotes => chain_has_quotes
      procedure :: get_chain_vegas => chain_get_vegas
      procedure :: get_chain_deltas => chain_get_deltas
      procedure :: get_chain_atm_vols => chain_get_atm_vols
      procedure :: get_chain_skews => chain_get_skews
      procedure :: compute_model_ivols_from_chain_data => chain_model_ivols
      procedure :: get_slice_varswap_strikes => chain_varswap_strikes
      procedure :: get_slices_as_chain => chain_get_slices
      procedure :: validate => chain_validate
      procedure :: print => chain_print
   end type option_chain_t

   public :: new_option_chain, slice_to_chain, get_uniform_chain, compute_var_swap_strike

contains

   !> build a chain and fill discount conventions (OptionChain.__post_init__)
   function new_option_chain(ttms, forwards, strikes_ttms, optiontypes_ttms, ids, discfactors, &
                             discount_rates, bid_ivs, ask_ivs, mid_ivs, ticker) result(chain)
      real(dp), intent(in) :: ttms(:), forwards(:)
      type(vec_t), intent(in) :: strikes_ttms(:)
      type(cvec_t), intent(in) :: optiontypes_ttms(:)
      character(len=*), intent(in), optional :: ids(:)
      real(dp), intent(in), optional :: discfactors(:), discount_rates(:)
      type(vec_t), intent(in), optional :: bid_ivs(:), ask_ivs(:), mid_ivs(:)
      character(len=*), intent(in), optional :: ticker
      type(option_chain_t) :: chain
      integer :: i
      chain%ttms = ttms
      chain%forwards = forwards
      chain%strikes_ttms = strikes_ttms
      chain%optiontypes_ttms = optiontypes_ttms
      allocate (chain%ids(size(ttms)))
      if (present(ids)) then
         chain%ids = ids
      else
         do i = 1, size(ttms)
            write (chain%ids(i), '(f0.2)') ttms(i)
         end do
      end if
      if (present(discfactors)) then
         chain%discfactors = discfactors
         chain%discount_rates = -log(discfactors)/ttms
      else if (present(discount_rates)) then
         chain%discount_rates = discount_rates
         chain%discfactors = exp(-discount_rates*ttms)
      else
         chain%discfactors = [(1.0_dp, i=1, size(ttms))]
         chain%discount_rates = [(0.0_dp, i=1, size(ttms))]
      end if
      if (present(bid_ivs)) chain%bid_ivs = bid_ivs
      if (present(ask_ivs)) chain%ask_ivs = ask_ivs
      if (present(mid_ivs)) chain%mid_ivs = mid_ivs
      if (present(ticker)) chain%ticker = ticker
      call chain%validate()
   end function new_option_chain

   !> stop with a message if dimensions or values are inconsistent
   subroutine chain_validate(self)
      class(option_chain_t), intent(in) :: self
      integer :: n, i, m
      n = size(self%ttms)
      if (n == 0) error stop 'option chain: ttms must be non-empty'
      if (any(self%ttms <= 0.0_dp)) error stop 'option chain: ttms must be positive'
      if (n > 1) then
         if (any(self%ttms(2:) - self%ttms(:n - 1) <= 0.0_dp)) error stop 'option chain: ttms must increase'
      end if
      if (size(self%forwards) /= n .or. any(self%forwards <= 0.0_dp)) &
         error stop 'option chain: forwards must be positive with one per ttm'
      if (size(self%strikes_ttms) /= n .or. size(self%optiontypes_ttms) /= n) &
         error stop 'option chain: strikes and option types must have one slice per ttm'
      do i = 1, n
         m = size(self%strikes_ttms(i)%v)
         if (m == 0) error stop 'option chain: empty strike slice'
         if (size(self%optiontypes_ttms(i)%v) /= m) error stop 'option chain: strikes/types size mismatch'
         if (any(self%strikes_ttms(i)%v <= 0.0_dp)) error stop 'option chain: strikes must be positive'
         if (allocated(self%bid_ivs) .and. allocated(self%ask_ivs)) then
            if (any(self%bid_ivs(i)%v > self%ask_ivs(i)%v)) error stop 'option chain: bid_ivs exceed ask_ivs'
         end if
      end do
   end subroutine chain_validate

   !> chain of the slices idx with their quotes (OptionChain.get_slices_as_chain by position)
   function chain_get_slices(self, idx) result(chain)
      class(option_chain_t), intent(in) :: self
      integer, intent(in) :: idx(:)
      type(option_chain_t) :: chain
      chain%ttms = self%ttms(idx)
      chain%forwards = self%forwards(idx)
      chain%discfactors = self%discfactors(idx)
      chain%discount_rates = self%discount_rates(idx)
      chain%strikes_ttms = self%strikes_ttms(idx)
      chain%optiontypes_ttms = self%optiontypes_ttms(idx)
      chain%ids = self%ids(idx)
      if (allocated(self%bid_ivs)) chain%bid_ivs = self%bid_ivs(idx)
      if (allocated(self%ask_ivs)) chain%ask_ivs = self%ask_ivs(idx)
      if (allocated(self%mid_ivs)) chain%mid_ivs = self%mid_ivs(idx)
      chain%ticker = self%ticker
   end function chain_get_slices

   pure integer function chain_n_slices(self)
      class(option_chain_t), intent(in) :: self
      chain_n_slices = size(self%ttms)
   end function chain_n_slices

   pure integer function chain_n_quotes(self)
      class(option_chain_t), intent(in) :: self
      integer :: i
      chain_n_quotes = 0
      do i = 1, size(self%ttms)
         chain_n_quotes = chain_n_quotes + size(self%strikes_ttms(i)%v)
      end do
   end function chain_n_quotes

   pure logical function chain_has_quotes(self)
      class(option_chain_t), intent(in) :: self
      chain_has_quotes = allocated(self%mid_ivs) .or. (allocated(self%bid_ivs) .and. allocated(self%ask_ivs))
   end function chain_has_quotes

   !> explicit mid IVs when supplied, otherwise the midpoint of bid and ask IVs
   function chain_get_mid_vols(self) result(mids)
      class(option_chain_t), intent(in) :: self
      type(vec_t), allocatable :: mids(:)
      integer :: i
      allocate (mids(size(self%ttms)))
      if (allocated(self%mid_ivs)) then
         mids = self%mid_ivs
      else if (allocated(self%bid_ivs) .and. allocated(self%ask_ivs)) then
         do i = 1, size(self%ttms)
            mids(i)%v = 0.5_dp*(self%bid_ivs(i)%v + self%ask_ivs(i)%v)
         end do
      else
         error stop 'option chain: mid vols require mid_ivs or both bid_ivs and ask_ivs'
      end if
   end function chain_get_mid_vols

   !> Black vegas at mid vols; is_unit_ttm_vega evaluates them at unit maturity
   function chain_get_vegas(self, is_unit_ttm_vega) result(vegas)
      class(option_chain_t), intent(in) :: self
      logical, intent(in), optional :: is_unit_ttm_vega
      type(vec_t), allocatable :: vegas(:), mids(:)
      logical :: unit
      real(dp) :: t
      integer :: i
      unit = .false.
      if (present(is_unit_ttm_vega)) unit = is_unit_ttm_vega
      mids = self%get_mid_vols()
      allocate (vegas(size(self%ttms)))
      do i = 1, size(self%ttms)
         t = self%ttms(i)
         if (unit) t = 1.0_dp
         vegas(i)%v = bsm_slice_vegas(t, self%forwards(i), self%strikes_ttms(i)%v, mids(i)%v)
      end do
   end function chain_get_vegas

   function chain_get_deltas(self) result(deltas)
      class(option_chain_t), intent(in) :: self
      type(vec_t), allocatable :: deltas(:), mids(:)
      integer :: i
      mids = self%get_mid_vols()
      allocate (deltas(size(self%ttms)))
      do i = 1, size(self%ttms)
         deltas(i)%v = bsm_slice_deltas(self%ttms(i), self%forwards(i), self%strikes_ttms(i)%v, mids(i)%v, &
                                        self%optiontypes_ttms(i)%v)
      end do
   end function chain_get_deltas

   !> mid vol of each slice linearly interpolated to the forward
   function chain_get_atm_vols(self) result(atm)
      class(option_chain_t), intent(in) :: self
      real(dp), allocatable :: atm(:)
      type(vec_t), allocatable :: mids(:)
      integer, allocatable :: order(:)
      integer :: i
      mids = self%get_mid_vols()
      allocate (atm(size(self%ttms)))
      do i = 1, size(self%ttms)
         order = argsort(self%strikes_ttms(i)%v)
         atm(i) = interp1(self%forwards(i), self%strikes_ttms(i)%v(order), mids(i)%v(order))
      end do
   end function chain_get_atm_vols

   !> (put vol - call vol)/atm vol at the given delta per slice
   function chain_get_skews(self, delta) result(skews)
      class(option_chain_t), intent(in) :: self
      real(dp), intent(in), optional :: delta
      real(dp), allocatable :: skews(:), atm(:), dp_(:), vp(:), dc(:), vc(:)
      type(vec_t), allocatable :: deltas(:), mids(:)
      logical, allocatable :: pm(:), cm(:)
      integer, allocatable :: o(:)
      real(dp) :: d
      integer :: i
      d = 0.25_dp
      if (present(delta)) d = delta
      deltas = self%get_chain_deltas()
      mids = self%get_mid_vols()
      atm = self%get_chain_atm_vols()
      allocate (skews(size(self%ttms)))
      do i = 1, size(self%ttms)
         pm = self%optiontypes_ttms(i)%v == 'P'
         cm = self%optiontypes_ttms(i)%v == 'C'
         if (.not. any(pm) .or. .not. any(cm)) error stop 'skew interpolation requires both put and call quotes'
         dp_ = pack(deltas(i)%v, pm); vp = pack(mids(i)%v, pm)
         dc = pack(deltas(i)%v, cm); vc = pack(mids(i)%v, cm)
         o = argsort(dp_); dp_ = dp_(o); vp = vp(o)
         o = argsort(dc); dc = dc(o); vc = vc(o)
         skews(i) = (interp1(-d, dp_, vp) - interp1(d, dc, vc))/atm(i)
      end do
   end function chain_get_skews

   !> invert model prices to Black implied vols slice by slice
   function chain_model_ivols(self, model_prices, forwards) result(ivols)
      class(option_chain_t), intent(in) :: self
      type(vec_t), intent(in) :: model_prices(:)
      real(dp), intent(in), optional :: forwards(:)
      type(vec_t), allocatable :: ivols(:)
      real(dp) :: f
      integer :: i
      allocate (ivols(size(self%ttms)))
      do i = 1, size(self%ttms)
         f = self%forwards(i)
         if (present(forwards)) f = forwards(i)
         ivols(i)%v = bsm_slice_implied_vols(self%ttms(i), f, self%strikes_ttms(i)%v, model_prices(i)%v, &
                                             self%optiontypes_ttms(i)%v, self%discfactors(i))
      end do
   end function chain_model_ivols

   !> variance swap strike per maturity replicated from undiscounted mid prices,
   !> floored with ATM vols when floor_with_atm_vols (default true)
   function chain_varswap_strikes(self, floor_with_atm_vols) result(k)
      class(option_chain_t), intent(in) :: self
      logical, intent(in), optional :: floor_with_atm_vols
      real(dp), allocatable :: k(:), prices(:), atm(:)
      type(vec_t), allocatable :: mids(:)
      logical, allocatable :: puts(:)
      logical :: floor_
      integer :: i
      floor_ = .true.
      if (present(floor_with_atm_vols)) floor_ = floor_with_atm_vols
      mids = self%get_mid_vols()
      allocate (k(size(self%ttms)))
      do i = 1, size(self%ttms)
         prices = bsm_slice_prices(self%ttms(i), self%forwards(i), self%strikes_ttms(i)%v, mids(i)%v, &
                                   self%optiontypes_ttms(i)%v)
         puts = self%optiontypes_ttms(i)%v == 'P'
         k(i) = compute_var_swap_strike(pack(self%strikes_ttms(i)%v, puts), pack(prices, puts), &
                                        pack(self%strikes_ttms(i)%v, .not. puts), pack(prices, .not. puts), &
                                        self%forwards(i), self%ttms(i))
      end do
      if (floor_) then
         atm = self%get_chain_atm_vols()
         k = max(atm, k)
      end if
   end function chain_varswap_strikes

   !> model-free variance swap strike (as a volatility) from out-of-the-money options:
   !> K_var = (2/T) sum dk_i O(K_i)/K_i^2 - (F/K_atm - 1)^2 / T; puts and calls are
   !> given on their own strike grids and joined by strike (utils/var_swap_pricer.py)
   function compute_var_swap_strike(put_strikes, puts, call_strikes, calls, forward, ttm) result(vs)
      real(dp), intent(in) :: put_strikes(:), puts(:), call_strikes(:), calls(:), forward, ttm
      real(dp) :: vs
      real(dp), allocatable :: strikes(:), strip(:), dk(:)
      integer :: n, i, j
      real(dp) :: total, atm_strike
      strikes = union_sorted(put_strikes, call_strikes)
      n = size(strikes)
      allocate (strip(n), dk(n))
      do i = 1, n
         strip(i) = nan()
         if (strikes(i) < forward) then
            do j = 1, size(put_strikes)
               if (put_strikes(j) == strikes(i)) strip(i) = puts(j)
            end do
         else
            do j = 1, size(call_strikes)
               if (call_strikes(j) == strikes(i)) strip(i) = calls(j)
            end do
         end if
         if (i == 1) then
            dk(i) = strikes(2) - strikes(1)
         else if (i == n) then
            dk(i) = strikes(i) - strikes(i - 1)
         else
            dk(i) = 0.5_dp*(strikes(i + 1) - strikes(i - 1))
         end if
      end do
      total = 2.0_dp*sum(dk*strip/strikes**2, mask=is_finite(strip))
      atm_strike = strikes(n)
      do i = 1, n
         if (strikes(i) >= forward) then
            atm_strike = strikes(i)
            exit
         end if
      end do
      vs = sqrt((total - (forward/atm_strike - 1.0_dp)**2)/ttm)
   end function compute_var_swap_strike

   !> single-slice chain (OptionChain.slice_to_chain)
   function slice_to_chain(ttm, forward, strikes, optiontypes, discfactor, id) result(chain)
      real(dp), intent(in) :: ttm, forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      character(len=*), intent(in), optional :: id
      type(option_chain_t) :: chain
      type(vec_t) :: k(1)
      type(cvec_t) :: t(1)
      real(dp) :: df
      character(len=16) :: ids(1)
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      k(1)%v = strikes
      allocate (t(1)%v(size(optiontypes)))
      t(1)%v = optiontypes
      if (present(id)) then
         ids(1) = id
      else
         write (ids(1), '(f0.2)') ttm
      end if
      chain = new_option_chain([ttm], [forward], k, t, ids=ids, discfactors=[df])
   end function slice_to_chain

   !> synthetic chain on a common strike grid with flat vol quotes; calls at strikes
   !> at or above the forward, puts below (OptionChain.get_uniform_chain)
   function get_uniform_chain(ttms, forwards, strikes, ids, flat_vol) result(chain)
      real(dp), intent(in) :: ttms(:), forwards(:), strikes(:)
      character(len=*), intent(in), optional :: ids(:)
      real(dp), intent(in), optional :: flat_vol
      type(option_chain_t) :: chain
      type(vec_t), allocatable :: k(:), bid(:), ask(:)
      type(cvec_t), allocatable :: t(:)
      real(dp), allocatable :: fwd(:)
      real(dp) :: v
      integer :: i, j, n
      n = size(ttms)
      v = 0.2_dp
      if (present(flat_vol)) v = flat_vol
      if (size(forwards) == n) then
         fwd = forwards
      else
         fwd = [(forwards(1), i=1, n)]
      end if
      allocate (k(n), t(n), bid(n), ask(n))
      do i = 1, n
         k(i)%v = strikes
         allocate (t(i)%v(size(strikes)))
         where (strikes >= fwd(i))
            t(i)%v = 'C'
         elsewhere
            t(i)%v = 'P'
         end where
         bid(i)%v = [(v, j=1, size(strikes))]
         ask(i)%v = bid(i)%v
      end do
      if (present(ids)) then
         chain = new_option_chain(ttms, fwd, k, t, ids=ids, bid_ivs=bid, ask_ivs=ask)
      else
         chain = new_option_chain(ttms, fwd, k, t, bid_ivs=bid, ask_ivs=ask)
      end if
   end function get_uniform_chain

   subroutine chain_print(self, unit)
      class(option_chain_t), intent(in) :: self
      integer, intent(in), optional :: unit
      integer :: u, i, j
      type(vec_t), allocatable :: mids(:)
      u = 6
      if (present(unit)) u = unit
      if (self%has_quotes()) mids = self%get_mid_vols()
      write (u, '(a,a)') 'option chain ', trim(self%ticker)
      do i = 1, size(self%ttms)
         write (u, '(a,a,a,f10.6,a,g16.8,a,f10.6)') 'slice ', trim(self%ids(i)), ': ttm=', self%ttms(i), &
            ' forward=', self%forwards(i), ' discfactor=', self%discfactors(i)
         do j = 1, size(self%strikes_ttms(i)%v)
            if (allocated(mids)) then
               write (u, '(4x,g16.8,1x,a2,1x,f10.6)') self%strikes_ttms(i)%v(j), self%optiontypes_ttms(i)%v(j), &
                  mids(i)%v(j)
            else
               write (u, '(4x,g16.8,1x,a2)') self%strikes_ttms(i)%v(j), self%optiontypes_ttms(i)%v(j)
            end if
         end do
      end do
   end subroutine chain_print

end module svm_option_chain
