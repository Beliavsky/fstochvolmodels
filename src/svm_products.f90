!> Product definitions and pathwise payoffs:
!>
!> * European and integrated-variance option payoffs on path arrays (products/payoffs.py);
!> * scheduled single-equity accumulators with close-only knock-out and signed settlement
!>   cash: terms, post-close state and its advance (products/accumulator.py);
!> * cash-settled worst-of barrier reverse convertibles: terms, touch state and payoff
!>   (products/barrier_reverse_convertible.py);
!> * within-step any-name lower-barrier probabilities under a frozen log diffusion, with
!>   conditional Frechet lower, independent and upper bounds (pricers/_barrier_monitoring.py).
!>
!> Indices are one-based: accumulator payment_indices(k) is the payment of fixing k, and
!> next_fixing returns the index of the first fixing after the cutoff (n_fixings + 1 if none).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_products
   use svm_kinds, only: dp, is_finite
   implicit none
   private

   real(dp), parameter, public :: ACCUMULATOR_TIME_TOL = 1e-12_dp
   integer, parameter, public :: DIRECTION_ACCUMULATOR = 1, DIRECTION_DECUMULATOR = 2
   integer, parameter, public :: MONITORING_SYNCHRONIZED = 1, MONITORING_MATURITY = 2
   integer, parameter, public :: TOUCH_CLEAR = 1, TOUCH_HIT = 2, TOUCH_UNRESOLVED = 3

   !> AccumulatorTerms (build with new_accumulator_terms)
   type, public :: accumulator_terms_t
      character(len=32) :: asset_id = '', currency = ''
      integer :: direction = DIRECTION_ACCUMULATOR
      real(dp) :: original_spot = 0.0_dp, barrier = 0.0_dp, notional = 0.0_dp
      real(dp), allocatable :: fixing_times(:), payment_times(:)
      integer, allocatable :: payment_indices(:)
   contains
      procedure :: knocked_out => at_knocked_out
      procedure :: fixing_cash => at_fixing_cash
   end type accumulator_terms_t

   !> AccumulatorState: post-close state with signed unpaid amounts per payment
   type, public :: accumulator_state_t
      character(len=32) :: asof = ''
      real(dp) :: elapsed = 0.0_dp
      real(dp), allocatable :: fixed_unpaid(:)
      logical :: stopped = .false., history_complete = .true.
   contains
      procedure :: next_fixing => as_next_fixing
      procedure :: outstanding_payments => as_outstanding
      procedure :: advance => as_advance
   end type accumulator_state_t

   !> BrcTerms: original fixings and absolute barriers per asset
   type, public :: brc_terms_t
      character(len=32), allocatable :: asset_ids(:)
      real(dp), allocatable :: fixings(:), barriers(:)
      real(dp) :: fixing_time = 0.0_dp, payment_time = 0.0_dp, face = 1.0_dp
      character(len=32) :: currency = ''
      integer :: monitoring = MONITORING_SYNCHRONIZED
   contains
      procedure :: loss_at_touch => bt_loss_at_touch
   end type brc_terms_t

   !> BrcState: historical touch evidence and optional final fixings
   type, public :: brc_state_t
      character(len=32) :: asof = ''
      integer :: touch = TOUCH_UNRESOLVED
      logical :: has_final_levels = .false.
      real(dp), allocatable :: final_levels(:)
      logical :: paid = .false.
   end type brc_state_t

   public :: vanilla_payoff, integrated_variance_payoff, new_accumulator_terms, accumulator_state_at_issue
   public :: new_brc_terms, brc_payoff, barrier_hit_weights

contains

   ! ---------------------------------------------------------------- payoffs

   !> standard call or put payoff on finite underlying values
   function vanilla_payoff(underlying, strike, option_type) result(p)
      real(dp), intent(in) :: underlying(:), strike
      character(len=*), intent(in) :: option_type
      real(dp) :: p(size(underlying))
      if (.not. all(is_finite(underlying))) error stop 'option underlying must contain only finite values'
      select case (trim(option_type))
      case ('C')
         p = max(underlying - strike, 0.0_dp)
      case ('P')
         p = max(strike - underlying, 0.0_dp)
      case default
         error stop 'option_type must be C or P'
      end select
   end function vanilla_payoff

   !> call or put on the integrated-variance increment of state(:, 1:k) at the observation
   !> matching expiry exactly; annualized divides the increment by expiry
   function integrated_variance_payoff(state, times, expiry, strike, option_type, annualized) result(p)
      real(dp), intent(in) :: state(:, :), times(:), expiry, strike
      character(len=*), intent(in) :: option_type
      logical, intent(in), optional :: annualized
      real(dp), allocatable :: p(:), increment(:)
      integer :: k, j
      if (count(times == expiry) /= 1) error stop 'expiry must match exactly one observation time'
      k = findloc(times, expiry, 1)
      if (.not. all(is_finite(state(:, 1:k))) .or. any(state(:, 1:k) < 0.0_dp)) &
         error stop 'integrated variance state must be finite and non-negative to expiry'
      do j = 2, k
         if (any(state(:, j) < state(:, j - 1))) error stop 'integrated variance state must be non-decreasing to expiry'
      end do
      increment = state(:, k) - state(:, 1)
      if (present(annualized)) then
         if (annualized) increment = increment/expiry
      end if
      p = vanilla_payoff(increment, strike, option_type)
   end function integrated_variance_payoff

   ! ---------------------------------------------------------------- accumulator

   !> validated terms; payment_indices are one-based and map fixings in order onto every payment
   function new_accumulator_terms(asset_id, direction, original_spot, barrier, notional, currency, fixing_times, &
                                  payment_times, payment_indices) result(t)
      character(len=*), intent(in) :: asset_id, currency
      integer, intent(in) :: direction
      real(dp), intent(in) :: original_spot, barrier, notional, fixing_times(:), payment_times(:)
      integer, intent(in) :: payment_indices(:)
      type(accumulator_terms_t) :: t
      real(dp), allocatable :: last_fixings(:), payments(:)
      integer :: k, n, np
      if (direction /= DIRECTION_ACCUMULATOR .and. direction /= DIRECTION_DECUMULATOR) &
         error stop 'direction must be DIRECTION_ACCUMULATOR or DIRECTION_DECUMULATOR'
      if (len_trim(asset_id) == 0 .or. len_trim(currency) == 0) error stop 'asset_id and currency must be explicit identifiers'
      if (.not. all(is_finite([original_spot, barrier, notional])) .or. original_spot <= 0.0_dp .or. &
          barrier <= 0.0_dp .or. notional <= 0.0_dp) error stop 'original_spot, barrier and notional must be finite and positive'
      if ((direction == DIRECTION_ACCUMULATOR .and. barrier <= original_spot) .or. &
          (direction == DIRECTION_DECUMULATOR .and. barrier >= original_spot)) &
         error stop 'barrier must be beyond original spot in the knock-out direction'
      n = size(fixing_times)
      np = size(payment_times)
      call check_times(fixing_times)
      call check_times(payment_times)
      if (size(payment_indices) /= n) error stop 'payment_indices must map fixings in order onto every payment'
      if (any(payment_indices(2:) < payment_indices(:n - 1))) &
         error stop 'payment_indices must map fixings in order onto every payment'
      do k = 1, np
         if (count(payment_indices == k) == 0) error stop 'payment_indices must map fixings in order onto every payment'
      end do
      if (minval(payment_indices) < 1 .or. maxval(payment_indices) > np) &
         error stop 'payment_indices must map fixings in order onto every payment'
      if (any(payment_times(payment_indices) + ACCUMULATOR_TIME_TOL < fixing_times)) error stop 'a payment precedes its fixing'
      allocate (last_fixings(np))
      do k = 1, n
         if (k == n) then
            last_fixings(payment_indices(k)) = fixing_times(k)
         else if (payment_indices(k) /= payment_indices(k + 1)) then
            last_fixings(payment_indices(k)) = fixing_times(k)
         end if
      end do
      payments = merge(last_fixings, payment_times, abs(payment_times - last_fixings) <= ACCUMULATOR_TIME_TOL)
      if (np > 1) then
         if (any(payments(2:) - payments(:np - 1) <= ACCUMULATOR_TIME_TOL)) &
            error stop 'payment mapping has ambiguous dates within the schedule tolerance'
      end if
      t%asset_id = asset_id
      t%currency = currency
      t%direction = direction
      t%original_spot = original_spot
      t%barrier = barrier
      t%notional = notional
      t%fixing_times = fixing_times
      t%payment_times = payments
      t%payment_indices = payment_indices
   contains
      subroutine check_times(a)
         real(dp), intent(in) :: a(:)
         integer :: m
         m = size(a)
         if (m == 0 .or. .not. all(is_finite(a))) error stop 'schedule times must be distinct, positive and increasing'
         if (a(1) <= ACCUMULATOR_TIME_TOL) error stop 'schedule times must be distinct, positive and increasing'
         if (m > 1) then
            if (any(a(2:) - a(:m - 1) <= ACCUMULATOR_TIME_TOL)) error stop 'schedule times must be distinct, positive and increasing'
         end if
      end subroutine check_times
   end function new_accumulator_terms

   !> inclusive barrier on observed native spot levels
   elemental logical function at_knocked_out(self, level)
      class(accumulator_terms_t), intent(in) :: self
      real(dp), intent(in) :: level
      if (self%direction == DIRECTION_ACCUMULATOR) then
         at_knocked_out = level >= self%barrier
      else
         at_knocked_out = level <= self%barrier
      end if
   end function at_knocked_out

   !> signed settlement amount on a surviving fixing at a native spot (geared below strike)
   elemental real(dp) function at_fixing_cash(self, level, strike_ratio) result(cash)
      class(accumulator_terms_t), intent(in) :: self
      real(dp), intent(in) :: level, strike_ratio
      real(dp) :: difference
      difference = level/self%original_spot - strike_ratio
      if (self%direction == DIRECTION_DECUMULATOR) difference = -difference
      cash = (self%notional/size(self%fixing_times))*(difference + min(difference, 0.0_dp))
   end function at_fixing_cash

   !> state at issue: no observed fixings or balances
   function accumulator_state_at_issue(terms, asof) result(s)
      type(accumulator_terms_t), intent(in) :: terms
      character(len=*), intent(in) :: asof
      type(accumulator_state_t) :: s
      integer :: k
      ! assign through an array constructor: building the result by structure constructor,
      ! allocate or move_alloc returns a corrupted component with a gfortran 15 snapshot
      s%asof = asof
      s%fixed_unpaid = [(0.0_dp, k = 1, size(terms%payment_times))]
   end function accumulator_state_at_issue

   !> one-based index of the first fixing strictly after the cutoff
   pure integer function as_next_fixing(self, terms) result(k)
      class(accumulator_state_t), intent(in) :: self
      type(accumulator_terms_t), intent(in) :: terms
      k = count(terms%fixing_times <= self%elapsed + ACCUMULATOR_TIME_TOL) + 1
   end function as_next_fixing

   !> one-based payment indices requiring discounts, in increasing payment-date order
   function as_outstanding(self, terms) result(indices)
      class(accumulator_state_t), intent(in) :: self
      type(accumulator_terms_t), intent(in) :: terms
      integer, allocatable :: indices(:)
      logical, allocatable :: active(:)
      integer :: observed, k
      if (size(self%fixed_unpaid) /= size(terms%payment_times)) error stop 'fixed_unpaid must align with original payment dates'
      observed = self%next_fixing(terms) - 1
      active = self%fixed_unpaid /= 0.0_dp
      if (any(active .and. terms%payment_times <= self%elapsed + ACCUMULATOR_TIME_TOL)) &
         error stop 'a settled payment cannot remain unpaid'
      do k = 1, size(active)
         if (active(k) .and. .not. any(terms%payment_indices(1:observed) == k)) &
            error stop 'cash cannot be fixed before its observation'
      end do
      if (.not. self%stopped) then
         do k = observed + 1, size(terms%fixing_times)
            active(terms%payment_indices(k)) = .true.
         end do
      end if
      indices = pack([(k, k=1, size(active))], active)
   end function as_outstanding

   !> apply new native closes (NaN for missing) then due payments; returns the new state and
   !> the net cash paid
   subroutine as_advance(self, terms, asof, elapsed, closes, strike_ratio, new_state, paid)
      class(accumulator_state_t), intent(in) :: self
      type(accumulator_terms_t), intent(in) :: terms
      character(len=*), intent(in) :: asof
      real(dp), intent(in) :: elapsed, closes(:), strike_ratio
      type(accumulator_state_t), intent(out) :: new_state
      real(dp), intent(out) :: paid
      integer, allocatable :: dummy(:)
      logical, allocatable :: due(:)
      integer :: first, last, j
      dummy = self%outstanding_payments(terms)
      if (.not. is_finite(elapsed) .or. elapsed < self%elapsed) error stop 'elapsed must advance monotonically'
      if (.not. is_finite(strike_ratio) .or. strike_ratio <= 0.0_dp) error stop 'strike_ratio must be positive and finite'
      first = self%next_fixing(terms)
      last = count(terms%fixing_times <= elapsed + ACCUMULATOR_TIME_TOL)
      if (size(closes) /= last - first + 1) error stop 'require a positive close or NaN per newly scheduled fixing'
      if (any(closes > huge(1.0_dp)) .or. any(closes <= 0.0_dp)) &
         error stop 'require a positive close or NaN per newly scheduled fixing'
      new_state = self
      do j = first, last
         if (new_state%stopped) exit
         if (closes(j - first + 1) /= closes(j - first + 1)) then
            new_state%history_complete = .false.
         else if (terms%knocked_out(closes(j - first + 1))) then
            new_state%stopped = .true.
         else if (new_state%history_complete) then
            new_state%fixed_unpaid(terms%payment_indices(j)) = new_state%fixed_unpaid(terms%payment_indices(j)) + &
                                                               terms%fixing_cash(closes(j - first + 1), strike_ratio)
         end if
      end do
      due = terms%payment_times <= elapsed + ACCUMULATOR_TIME_TOL
      paid = sum(new_state%fixed_unpaid, mask=due)
      where (due) new_state%fixed_unpaid = 0.0_dp
      new_state%asof = asof
      new_state%elapsed = elapsed
   end subroutine as_advance

   ! ---------------------------------------------------------------- barrier reverse convertible

   function new_brc_terms(asset_ids, fixings, barriers, fixing_time, payment_time, currency, monitoring, face) result(t)
      character(len=*), intent(in) :: asset_ids(:), currency
      real(dp), intent(in) :: fixings(:), barriers(:), fixing_time, payment_time
      integer, intent(in), optional :: monitoring
      real(dp), intent(in), optional :: face
      type(brc_terms_t) :: t
      integer :: i, j, n
      n = size(asset_ids)
      if (n == 0) error stop 'unique asset IDs are required'
      do i = 1, n
         if (len_trim(asset_ids(i)) == 0) error stop 'unique asset IDs are required'
         do j = 1, i - 1
            if (asset_ids(i) == asset_ids(j)) error stop 'unique asset IDs are required'
         end do
      end do
      if (size(fixings) /= n .or. any(fixings <= 0.0_dp) .or. .not. all(is_finite(fixings))) &
         error stop 'fixings must contain one positive level per asset'
      if (size(barriers) /= n .or. any(barriers <= 0.0_dp) .or. .not. all(is_finite(barriers))) &
         error stop 'barriers must contain one positive level per asset'
      if (any(barriers > fixings)) error stop 'barriers must not exceed original fixings'
      if (.not. is_finite(fixing_time) .or. .not. is_finite(payment_time)) error stop 'fixing and payment times must be finite'
      if (payment_time < fixing_time) error stop 'payment precedes final fixing'
      if (len_trim(currency) == 0) error stop 'currency must be explicit'
      t%asset_ids = asset_ids
      t%fixings = fixings
      t%barriers = barriers
      t%fixing_time = fixing_time
      t%payment_time = payment_time
      t%currency = currency
      if (present(monitoring)) t%monitoring = monitoring
      if (present(face)) t%face = face
      if (.not. is_finite(t%face) .or. t%face <= 0.0_dp) error stop 'face must be strictly positive'
   end function new_brc_terms

   !> loss per unit face if knocked in, from worst performance; levels(paths, assets)
   function bt_loss_at_touch(self, levels) result(loss)
      class(brc_terms_t), intent(in) :: self
      real(dp), intent(in) :: levels(:, :)
      real(dp) :: loss(size(levels, 1))
      integer :: k
      do k = 1, size(levels, 1)
         loss(k) = max(1.0_dp - minval(levels(k, :)/self%fixings), 0.0_dp)
      end do
   end function bt_loss_at_touch

   !> undiscounted cash per path from final levels(paths, assets) in contractual order and
   !> knock-in weights in [0, 1] (ignored under maturity-only monitoring)
   function brc_payoff(terms, coupon, levels, knock_in_weight) result(cash)
      type(brc_terms_t), intent(in) :: terms
      real(dp), intent(in) :: coupon, levels(:, :)
      real(dp), intent(in), optional :: knock_in_weight(:)
      real(dp) :: cash(size(levels, 1)), hit(size(levels, 1))
      integer :: k
      if (any(levels <= 0.0_dp) .or. .not. all(is_finite(levels))) error stop 'invalid final fixing levels'
      if (terms%monitoring == MONITORING_MATURITY) then
         do k = 1, size(levels, 1)
            hit(k) = merge(1.0_dp, 0.0_dp, any(levels(k, :) <= terms%barriers))
         end do
      else
         if (.not. present(knock_in_weight)) error stop 'continuous payoff requires resolved knock_in_weight'
         if (any(knock_in_weight < 0.0_dp .or. knock_in_weight > 1.0_dp)) error stop 'invalid knock-in weights'
         hit = knock_in_weight
      end if
      cash = terms%face*(1.0_dp + coupon - hit*terms%loss_at_touch(levels))
   end function brc_payoff

   ! ---------------------------------------------------------------- barrier monitoring

   !> conditional (upper-bound, independent, lower-bound) any-name hit probabilities per path
   !> from Brownian-bridge crossing probabilities exp(-2 log(L/B) log(R/B) / var) on each
   !> eligible interval; levels and cumulative are (paths, times, assets), indices select
   !> assets with barriers, eligible(interval, selected asset)
   function barrier_hit_weights(levels, cumulative, indices, barriers, eligible) result(res)
      real(dp), intent(in) :: levels(:, :, :), cumulative(:, :, :), barriers(:)
      integer, intent(in) :: indices(:)
      logical, intent(in) :: eligible(:, :)
      real(dp), allocatable :: res(:, :)
      real(dp) :: surv_lo, surv_mid, surv_hi, max_hit, sum_hit, independent, left, right, var, exponent, p
      integer :: path, t, j, idx
      if (any(shape(cumulative) /= shape(levels)) .or. size(barriers) /= size(indices) .or. &
          size(eligible, 2) /= size(indices) .or. size(eligible, 1) >= size(levels, 2) .or. any(indices < 1) .or. &
          any(indices > size(levels, 3)) .or. .not. all(is_finite(barriers)) .or. any(barriers <= 0.0_dp)) &
         error stop 'barriers and eligibility must match the selected assets and intervals'
      allocate (res(size(levels, 1), 3))
      do path = 1, size(levels, 1)
         surv_lo = 1.0_dp; surv_mid = 1.0_dp; surv_hi = 1.0_dp
         do t = 1, size(eligible, 1)
            max_hit = 0.0_dp; sum_hit = 0.0_dp; independent = 1.0_dp
            do j = 1, size(indices)
               if (.not. eligible(t, j)) cycle
               idx = indices(j)
               left = levels(path, t, idx)
               right = levels(path, t + 1, idx)
               var = cumulative(path, t + 1, idx) - cumulative(path, t, idx)
               if (min(left, right) <= barriers(j)) then
                  max_hit = 1.0_dp; sum_hit = 1.0_dp; independent = 0.0_dp
                  exit
               end if
               if (var > 0.0_dp) then
                  exponent = -2.0_dp*log(left/barriers(j))*log(right/barriers(j))/var
                  p = exp(exponent)
                  max_hit = max(max_hit, p)
                  sum_hit = sum_hit + p
                  independent = independent*(-expm1_(exponent))
               end if
            end do
            surv_lo = surv_lo*max(0.0_dp, 1.0_dp - sum_hit)
            surv_mid = surv_mid*independent
            surv_hi = surv_hi*(1.0_dp - max_hit)
            if (surv_hi == 0.0_dp) exit
         end do
         res(path, 1) = 1.0_dp - surv_hi
         res(path, 2) = 1.0_dp - surv_mid
         res(path, 3) = 1.0_dp - surv_lo
      end do
   contains
      pure real(dp) function expm1_(x)
         real(dp), intent(in) :: x
         real(dp) :: u
         u = exp(x)
         if (u == 1.0_dp) then
            expm1_ = x
         else if (u - 1.0_dp == -1.0_dp) then
            expm1_ = -1.0_dp
         else
            expm1_ = (u - 1.0_dp)*x/log(u)
         end if
      end function expm1_
   end function barrier_hit_weights

end module svm_products
