!> Pricers of the structured products on the correlated local-vol basket:
!>
!> * accumulators by forward density: the surviving law of the native log-forward is
!>   propagated between fixings (two implicit Euler half-steps, then Crank-Nicolson),
!>   projected on the closing barrier at each fixing, and integrated against the signed
!>   fixing cash at its payment discount; successive mesh refinements certify the PV and
!>   the par strike (pricers/accumulator.py: quote_accumulator_strike, value_accumulator);
!> * worst-of barrier reverse convertibles by Monte Carlo on correlated daily paths with
!>   conditional Frechet bounds on the synchronized continuous knock-in and independent
!>   group standard errors (pricers/barrier_reverse_convertible.py: value_brc_batch,
!>   value_brc, quote_brc_coupon).
!>
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_product_pricers
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: linspace, union_sorted, searchsorted_left
   use svm_pde_grids, only: grid1d_t, grid1d_uniform
   use svm_pde_1d, only: PDE_FORWARD, pde1d_solver_t, pde_solution_1d_t, pair_natural, boundary_pair_t, &
                         prepared_forward_steps_t, new_prepared_forward_steps
   use svm_lsv, only: lsv_mc_config_t
   use svm_basket, only: correlated_local_vol_model_t, quanto_provider_1d_t, monitoring_grid, basket_simulate_block, &
                         basket_paths_t
   use svm_products, only: accumulator_terms_t, accumulator_state_t, accumulator_state_at_issue, brc_terms_t, &
                           brc_state_t, barrier_hit_weights, DIRECTION_ACCUMULATOR, DIRECTION_DECUMULATOR, &
                           MONITORING_SYNCHRONIZED, MONITORING_MATURITY, TOUCH_CLEAR, TOUCH_HIT, TOUCH_UNRESOLVED
   implicit none
   private

   integer, parameter, public :: STATUS_OK = 1, STATUS_FIXED = 2, STATUS_SETTLED = 3, STATUS_UNRESOLVED_HISTORY = 4, &
                                 STATUS_ZERO_EXPOSURE = 5, STATUS_UNCERTIFIED = 6, STATUS_PAID = 7, &
                                 STATUS_DEPENDENCE_TOLERANCE_EXCEEDED = 8

   !> AccumulatorPdeConfig
   type, public :: accumulator_pde_config_t
      integer :: nodes = 1601
      real(dp) :: half_width = 1.2_dp
      integer :: substeps = 4
      integer :: max_refinements = 2
      real(dp) :: pv_tolerance_bp = 0.25_dp, strike_tolerance_bp = 0.5_dp
      real(dp) :: mass_tolerance = 1e-9_dp, boundary_tolerance = 1e-8_dp
   end type accumulator_pde_config_t

   !> AccumulatorDiagnostics
   type, public :: accumulator_diagnostics_t
      integer :: nodes = 0, substeps = 0, refinements = 0
      real(dp) :: half_width = 0.0_dp
      real(dp), allocatable :: survival(:)
      real(dp) :: peak_negative_mass = 0.0_dp, peak_boundary_mass = 0.0_dp, peak_mass_error = 0.0_dp
      real(dp) :: pv_change_bp = 0.0_dp, strike_change_bp = 0.0_dp
      logical :: has_strike_change = .false.
   end type accumulator_diagnostics_t

   !> AccumulatorValue
   type, public :: accumulator_value_t
      real(dp) :: value = 0.0_dp, future_fixings_pv = 0.0_dp, fixed_unpaid_pv = 0.0_dp
      character(len=32) :: currency = '', asof = ''
      integer :: status = STATUS_OK
      logical :: has_diagnostics = .false.
      type(accumulator_diagnostics_t) :: diagnostics
   end type accumulator_value_t

   !> AccumulatorQuote
   type, public :: accumulator_quote_t
      real(dp) :: strike_ratio = 0.0_dp, par_residual = 0.0_dp
      character(len=32) :: currency = '', asof = ''
      integer :: status = STATUS_OK
      logical :: has_diagnostics = .false.
      type(accumulator_diagnostics_t) :: diagnostics
   end type accumulator_quote_t

   !> surviving law reduced to discounted fixing masses and spot levels (fixing, node)
   type :: surviving_law_t
      type(accumulator_terms_t) :: terms
      real(dp), allocatable :: discounted(:, :), levels(:, :)
      real(dp) :: bracket(2) = 0.0_dp
   contains
      procedure :: pv => law_pv
   end type surviving_law_t

   !> BrcConfig
   type, public :: brc_config_t
      type(lsv_mc_config_t) :: mc = lsv_mc_config_t(steps_per_year=252)
      integer :: groups_per_block = 4096
      real(dp) :: dependence_budget_bp = 1.0_dp
      integer :: initial_refinement = 0, max_refinement = 1
   end type brc_config_t

   !> BrcRequest
   type, public :: brc_request_t
      type(brc_terms_t) :: terms
      type(brc_state_t) :: state
      real(dp) :: coupon = 0.0_dp, discount_factor = 1.0_dp
      character(len=32) :: discount_currency = ''
   end type brc_request_t

   !> BrcValue
   type, public :: brc_value_t
      real(dp) :: value = 0.0_dp, redemption_pv = 0.0_dp, coupon_pv = 0.0_dp, standard_error = 0.0_dp
      real(dp) :: expected_loss = 0.0_dp, loss_error = 0.0_dp, hit_probability = 0.0_dp, loss_bounds(2) = 0.0_dp
      real(dp) :: width_upper_bp = 0.0_dp
      integer :: monitoring = MONITORING_SYNCHRONIZED, status = STATUS_OK, refinement = 0, n_groups = 0
      character(len=32) :: asof = ''
      integer :: seed = -1, steps_per_year = 0
      real(dp), allocatable :: refinement_history(:)
   end type brc_value_t

   !> BrcQuote
   type, public :: brc_quote_t
      real(dp) :: coupon = 0.0_dp, standard_error = 0.0_dp, coupon_bounds(2) = 0.0_dp
      type(brc_value_t) :: valuation
   end type brc_quote_t

   public :: quote_accumulator_strike, value_accumulator, value_brc_batch, value_brc, quote_brc_coupon

contains

   real(dp) function nan()
      use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
      nan = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   integer function asset_index(model, asset_id) result(idx)
      type(correlated_local_vol_model_t), intent(in) :: model
      character(len=*), intent(in) :: asset_id
      integer :: i
      idx = 0
      do i = 1, size(model%asset_ids)
         if (model%asset_ids(i) == asset_id) idx = i
      end do
   end function asset_index

   ! ---------------------------------------------------------------- accumulator

   !> discounts per payment from the factors of the outstanding payments
   function payment_discounts(terms, state, model, factors, currency) result(d)
      type(accumulator_terms_t), intent(in) :: terms
      type(accumulator_state_t), intent(in) :: state
      type(correlated_local_vol_model_t), intent(in), optional :: model
      real(dp), intent(in) :: factors(:)
      character(len=*), intent(in) :: currency
      real(dp), allocatable :: d(:)
      integer, allocatable :: indices(:)
      if (currency /= terms%currency) error stop 'discount and settlement currency must agree'
      if (present(model)) then
         if (model%asof /= state%asof .or. model%settlement_currency /= currency) &
            error stop 'model and state asof and settlement currency must agree'
         if (asset_index(model, terms%asset_id) == 0) error stop 'model is missing the contractual asset'
      end if
      indices = state%outstanding_payments(terms)
      if (size(factors) /= size(indices) .or. .not. all(is_finite(factors)) .or. any(factors <= 0.0_dp)) &
         error stop 'require one positive finite discount per outstanding payment'
      allocate (d(size(terms%payment_times)))
      d = 0.0_dp
      d(indices) = factors
   end function payment_discounts

   real(dp) function law_pv(self, strike) result(pv)
      class(surviving_law_t), intent(in) :: self
      real(dp), intent(in) :: strike
      pv = sum(self%discounted*self%terms%fixing_cash(self%levels, strike))
   end function law_pv

   !> propagate and project the surviving law on a uniform mesh (_surviving_law)
   subroutine surviving_law(terms, state, model, discounts, nodes, width, substeps, law, survival, negative, boundary, &
                            mass_error)
      type(accumulator_terms_t), intent(in) :: terms
      type(accumulator_state_t), intent(in) :: state
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: discounts(:), width
      integer, intent(in) :: nodes, substeps
      type(surviving_law_t), intent(out) :: law
      real(dp), allocatable, intent(out) :: survival(:)
      real(dp), intent(out) :: negative, boundary, mass_error
      type(quanto_provider_1d_t) :: provider
      type(grid1d_t) :: grid
      type(pde1d_solver_t) :: implicit, centred
      type(pde_solution_1d_t) :: sol
      type(prepared_forward_steps_t) :: prepared
      type(boundary_pair_t) :: bounds
      real(dp), allocatable :: cell_width(:), fixings(:), forwards(:, :), log_barriers(:), density(:), keep(:), mass(:)
      real(dp), allocatable :: knots(:), mesh(:), interior(:), extra(:), damping(:), segment(:)
      real(dp) :: previous_mass, start, end, remaining, dist
      integer :: idx, first, nf, j, count_, k, loc, pass
      logical :: use_prepared
      idx = asset_index(model, terms%asset_id)
      provider = model%marginal_pde_coefficient_provider(terms%asset_id)
      grid = grid1d_uniform(-width, width, nodes)
      cell_width = grid%cell_edges(2:) - grid%cell_edges(:nodes)
      first = state%next_fixing(terms)
      nf = size(terms%fixing_times) - first + 1
      fixings = terms%fixing_times(first:) - state%elapsed
      forwards = model%log_forwards(fixings)
      log_barriers = log(terms%barrier) - forwards(:, idx)
      allocate (law%levels(nf, nodes), law%discounted(nf, nodes))
      do j = 1, nf
         law%levels(j, :) = exp(forwards(j, idx) + grid%nodes)
      end do
      if (.not. all(is_finite(law%levels)) .or. any(law%levels <= 0.0_dp)) &
         error stop 'log-forward domain exceeds representable spot levels'
      law%terms = terms
      law%bracket = [minval(law%levels), maxval(law%levels)]
      allocate (survival(0))
      negative = 0.0_dp; boundary = 0.0_dp; mass_error = 0.0_dp
      previous_mass = 1.0_dp
      density = grid%project_delta(0.0_dp)
      implicit%config%theta = 1.0_dp
      centred%config%theta = 0.5_dp
      bounds = pair_natural()
      use_prepared = .not. provider%is_time_dependent
      if (use_prepared) prepared = new_prepared_forward_steps(grid, provider, bounds)
      knots = union_sorted(model%curve_times, model%surfaces(idx)%times)
      start = 0.0_dp
      do j = 1, nf
         end = fixings(j)
         count_ = substeps*max(1, ceiling((end - start)*252.0_dp - 1e-10_dp))
         mesh = linspace(start, end, count_ + 1)
         interior = pack(knots, knots > start .and. knots < end)
         allocate (extra(0))
         do k = 1, size(interior)
            loc = searchsorted_left(mesh, interior(k))
            dist = min(interior(k) - mesh(loc - 1), mesh(loc) - interior(k))
            if (dist > 1e-12_dp) extra = [extra, interior(k)]
         end do
         mesh = union_sorted(mesh, extra)
         deallocate (extra)
         damping = [start, start + (mesh(2) - start)*0.5_dp, mesh(2)]
         do pass = 1, 2
            if (pass == 1) then
               segment = damping
            else
               segment = mesh(2:)
            end if
            if (size(segment) < 2) cycle
            if (use_prepared) then
               negative = max(negative, prepared%advance(segment, merge(1.0_dp, 0.5_dp, pass == 1), density))
            else if (pass == 1) then
               sol = implicit%solve(grid, provider, bounds, PDE_FORWARD, segment, density)
               density = sol%values
               negative = max(negative, maxval(sol%diagnostics%negative_mass))
            else
               sol = centred%solve(grid, provider, bounds, PDE_FORWARD, segment, density)
               density = sol%values
               negative = max(negative, maxval(sol%diagnostics%negative_mass))
            end if
            mass_error = max(mass_error, abs(grid%integrate(density) - previous_mass))
            boundary = max(boundary, abs(density(1))*grid%weights(1) + abs(density(nodes))*grid%weights(nodes))
         end do
         keep = min(max((log_barriers(j) - grid%cell_edges(:nodes))/cell_width, 0.0_dp), 1.0_dp)
         if (terms%direction == DIRECTION_DECUMULATOR) keep = 1.0_dp - keep
         density = density*keep
         mass = density*grid%weights
         remaining = sum(mass)
         mass_error = max(mass_error, remaining - previous_mass, -remaining)
         survival = [survival, remaining]
         law%discounted(j, :) = discounts(terms%payment_indices(first + j - 1))*mass
         previous_mass = remaining
         start = end
      end do
   end subroutine surviving_law

   !> Brent root of the par strike on [a, b] (scipy brentq, xtol 1e-13)
   real(dp) function par_strike(law, a0, b0) result(b)
      type(surviving_law_t), intent(in) :: law
      real(dp), intent(in) :: a0, b0
      real(dp) :: a, c, d, e, fa, fb, fc, tol, m, p, q, r, s
      integer :: it
      a = a0; b = b0
      fa = law%pv(a); fb = law%pv(b)
      c = a; fc = fa; d = b - a; e = d
      do it = 1, 200
         if (fb*fc > 0.0_dp) then
            c = a; fc = fa; d = b - a; e = d
         end if
         if (abs(fc) < abs(fb)) then
            a = b; b = c; c = a
            fa = fb; fb = fc; fc = fa
         end if
         tol = 2.0_dp*4.0_dp*epsilon(1.0_dp)*abs(b) + 0.5_dp*1e-13_dp
         m = 0.5_dp*(c - b)
         if (abs(m) <= tol .or. fb == 0.0_dp) return
         if (abs(e) >= tol .and. abs(fa) > abs(fb)) then
            s = fb/fa
            if (a == c) then
               p = 2.0_dp*m*s
               q = 1.0_dp - s
            else
               q = fa/fc
               r = fb/fc
               p = s*(2.0_dp*m*q*(q - r) - (b - a)*(r - 1.0_dp))
               q = (q - 1.0_dp)*(r - 1.0_dp)*(s - 1.0_dp)
            end if
            if (p > 0.0_dp) then
               q = -q
            else
               p = -p
            end if
            if (2.0_dp*p < min(3.0_dp*m*q - abs(tol*q), abs(e*q))) then
               e = d
               d = p/q
            else
               d = m
               e = m
            end if
         else
            d = m
            e = m
         end if
         a = b
         fa = fb
         if (abs(d) > tol) then
            b = b + d
         else
            b = b + sign(tol, m)
         end if
         fb = law%pv(b)
      end do
   end function par_strike

   !> successive refined valuations certifying the PV (and the strike for a quote)
   subroutine calculate(terms, state, model, discounts, config, is_quote, locked_strike, strike, value, status, diag, has_diag)
      type(accumulator_terms_t), intent(in) :: terms
      type(accumulator_state_t), intent(in) :: state
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: discounts(:), locked_strike
      type(accumulator_pde_config_t), intent(in) :: config
      logical, intent(in) :: is_quote
      real(dp), intent(out) :: strike, value
      integer, intent(out) :: status
      type(accumulator_diagnostics_t), intent(out) :: diag
      logical, intent(out) :: has_diag
      type(surviving_law_t) :: law, previous
      real(dp), allocatable :: survival(:)
      real(dp) :: width, negative, boundary, mass_error, pv_delta, strike_delta, previous_strike, bounds(2), growth
      real(dp) :: sgn, sigma, horizon, loading, trial
      integer :: nodes, steps, level, idx
      logical :: healthy, have_previous, have_strike
      nodes = config%nodes
      width = config%half_width
      steps = config%substeps
      have_previous = .false.
      previous_strike = nan()
      has_diag = .true.
      do level = 0, config%max_refinements
         call surviving_law(terms, state, model, discounts, nodes, width, steps, law, survival, negative, boundary, mass_error)
         healthy = negative <= config%mass_tolerance .and. mass_error <= config%mass_tolerance .and. &
                   boundary <= config%boundary_tolerance
         strike = locked_strike
         have_strike = .not. is_quote
         if (is_quote) then
            if (.not. any(survival > 0.0_dp) .and. healthy) then
               strike = nan(); value = nan(); status = STATUS_ZERO_EXPOSURE
               has_diag = .false.
               return
            end if
            sgn = merge(1.0_dp, -1.0_dp, terms%direction == DIRECTION_ACCUMULATOR)
            bounds = law%bracket/terms%original_spot
            if (sgn*law%pv(bounds(1)) >= 0.0_dp .and. 0.0_dp >= sgn*law%pv(bounds(2))) then
               strike = par_strike(law, bounds(1), bounds(2))
               have_strike = .true.
            else
               healthy = .false.
               strike = nan()
            end if
         end if
         value = nan()
         if (have_strike) value = law%pv(strike)
         pv_delta = huge(1.0_dp)
         strike_delta = huge(1.0_dp)
         if (have_previous .and. have_strike) then
            pv_delta = abs(value - previous%pv(strike))*1e4_dp/terms%notional
            if (is_quote .and. previous_strike == previous_strike) strike_delta = abs(strike - previous_strike)*1e4_dp
         end if
         diag%nodes = nodes
         diag%half_width = width
         diag%substeps = steps
         diag%refinements = level
         diag%survival = survival
         diag%peak_negative_mass = negative
         diag%peak_boundary_mass = boundary
         diag%peak_mass_error = mass_error
         diag%pv_change_bp = pv_delta
         diag%has_strike_change = is_quote
         diag%strike_change_bp = strike_delta
         if (healthy .and. pv_delta <= config%pv_tolerance_bp) then
            if (.not. is_quote) then
               status = STATUS_OK
               return
            else if (strike_delta <= config%strike_tolerance_bp .and. abs(value) <= terms%notional*1e-5_dp) then
               status = STATUS_OK
               return
            end if
         end if
         previous = law
         have_previous = .true.
         previous_strike = strike
         growth = 1.0_dp
         if (boundary > config%boundary_tolerance) then
            idx = asset_index(model, terms%asset_id)
            sigma = maxval(model%surfaces(idx)%values)
            horizon = terms%fixing_times(size(terms%fixing_times)) - state%elapsed
            loading = abs(model%fx_vols(idx)*model%equity_fx_correlations(idx))
            trial = 7.0_dp*sigma*sqrt(horizon) + horizon*sigma*(0.5_dp*sigma + loading)
            growth = min(max(trial/width, 1.5_dp), 3.5_dp)
         end if
         nodes = 2*ceiling((nodes - 1)/2.0_dp*sqrt(2.0_dp)*growth) + 1
         width = width*growth
         steps = steps*2
      end do
      strike = nan(); value = nan(); status = STATUS_UNCERTIFIED
   end subroutine calculate

   !> zero-premium issue strike as a ratio to the original spot (quote_accumulator_strike)
   function quote_accumulator_strike(terms, model, discount_factors, discount_currency, config) result(q)
      type(accumulator_terms_t), intent(in) :: terms
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: discount_factors(:)
      character(len=*), intent(in) :: discount_currency
      type(accumulator_pde_config_t), intent(in), optional :: config
      type(accumulator_quote_t) :: q
      type(accumulator_pde_config_t) :: cfg
      type(accumulator_state_t) :: state
      real(dp), allocatable :: discounts(:), spots(:)
      integer :: idx
      if (present(config)) cfg = config
      call check_config(cfg)
      state = accumulator_state_at_issue(terms, model%asof)
      discounts = payment_discounts(terms, state, model, discount_factors, discount_currency)
      idx = asset_index(model, terms%asset_id)
      spots = model%spots()
      if (abs(spots(idx) - terms%original_spot) > 1e-12_dp*abs(terms%original_spot)) &
         error stop 'issue quote requires original spot equal to current model spot'
      call calculate(terms, state, model, discounts, cfg, .true., nan(), q%strike_ratio, q%par_residual, q%status, &
                     q%diagnostics, q%has_diagnostics)
      q%currency = terms%currency
      q%asof = state%asof
   end function quote_accumulator_strike

   !> mark the locked strike after the as-of close and all payments due (value_accumulator)
   function value_accumulator(terms, state, model, strike_ratio, discount_factors, discount_currency, config) result(v)
      type(accumulator_terms_t), intent(in) :: terms
      type(accumulator_state_t), intent(in) :: state
      type(correlated_local_vol_model_t), intent(in), optional :: model
      real(dp), intent(in) :: strike_ratio, discount_factors(:)
      character(len=*), intent(in) :: discount_currency
      type(accumulator_pde_config_t), intent(in), optional :: config
      type(accumulator_value_t) :: v
      type(accumulator_pde_config_t) :: cfg
      real(dp), allocatable :: discounts(:)
      real(dp) :: fixed, future, strike
      if (present(config)) cfg = config
      call check_config(cfg)
      if (.not. is_finite(strike_ratio) .or. strike_ratio <= 0.0_dp) error stop 'strike_ratio must be positive and finite'
      discounts = payment_discounts(terms, state, model, discount_factors, discount_currency)
      fixed = dot_product(state%fixed_unpaid, discounts)
      if (.not. state%history_complete) then
         if (state%stopped .or. state%next_fixing(terms) == size(terms%fixing_times) + 1) then
            future = 0.0_dp
         else
            future = nan()
         end if
         fixed = nan()
         v%status = STATUS_UNRESOLVED_HISTORY
      else if (state%stopped .or. state%next_fixing(terms) == size(terms%fixing_times) + 1) then
         future = 0.0_dp
         v%status = merge(STATUS_FIXED, STATUS_SETTLED, any(state%fixed_unpaid /= 0.0_dp))
      else
         if (.not. present(model)) error stop 'a live stochastic position requires a market model'
         call calculate(terms, state, model, discounts, cfg, .false., strike_ratio, strike, future, v%status, &
                        v%diagnostics, v%has_diagnostics)
      end if
      v%value = fixed + future
      v%future_fixings_pv = future
      v%fixed_unpaid_pv = fixed
      v%currency = terms%currency
      v%asof = state%asof
   end function value_accumulator

   subroutine check_config(c)
      type(accumulator_pde_config_t), intent(in) :: c
      if (c%nodes < 5 .or. c%substeps < 1 .or. c%max_refinements < 1) &
         error stop 'nodes >= 5, substeps >= 1 and max_refinements >= 1 required'
      if (mod(c%nodes, 2) == 0) error stop 'nodes must be odd to represent the initial point mass'
      if (.not. all(is_finite([c%half_width, c%pv_tolerance_bp, c%strike_tolerance_bp, c%mass_tolerance, &
                                c%boundary_tolerance])) .or. c%half_width <= 0.0_dp .or. c%pv_tolerance_bp <= 0.0_dp .or. &
          c%strike_tolerance_bp <= 0.0_dp .or. c%mass_tolerance <= 0.0_dp .or. c%boundary_tolerance <= 0.0_dp) &
         error stop 'accumulator tolerances and half_width must be finite and positive'
   end subroutine check_config

   ! ---------------------------------------------------------------- barrier reverse convertible

   subroutine validate_request(req, model)
      type(brc_request_t), intent(in) :: req
      type(correlated_local_vol_model_t), intent(in), optional :: model
      integer :: i
      if (req%terms%currency /= req%discount_currency) error stop 'contract, discount and model settlement currency must agree'
      if (present(model)) then
         if (req%terms%currency /= model%settlement_currency) &
            error stop 'contract, discount and model settlement currency must agree'
         if (req%state%asof /= model%asof) error stop 'state and model as-of mismatch'
         do i = 1, size(req%terms%asset_ids)
            if (asset_index(model, req%terms%asset_ids(i)) == 0) error stop 'missing required asset IDs'
         end do
      end if
      if (.not. is_finite(req%coupon) .or. .not. is_finite(req%discount_factor) .or. req%discount_factor <= 0.0_dp) &
         error stop 'invalid coupon or discount'
      if (req%state%has_final_levels) then
         if (size(req%state%final_levels) /= size(req%terms%fixings)) error stop 'final levels must match the contract'
      end if
      if ((req%state%paid .and. req%terms%payment_time > 0.0_dp) .or. &
          (req%terms%fixing_time > 0.0_dp .and. req%state%has_final_levels)) &
         error stop 'future payment or fixing recorded as historical'
      if (req%terms%payment_time < 0.0_dp .and. .not. req%state%paid) &
         error stop 'past payment must have an explicit paid state'
   end subroutine validate_request

   !> deterministic or unresolved results before requesting paths; resolved is false when
   !> paths are needed
   subroutine resolve_request(req, model, value, resolved)
      type(brc_request_t), intent(in) :: req
      type(correlated_local_vol_model_t), intent(in), optional :: model
      type(brc_value_t), intent(out) :: value
      logical, intent(out) :: resolved
      real(dp) :: loss, hit, shortfall(1), df_face, err
      real(dp), allocatable :: spots(:)
      logical :: terminal_hit, unresolved, any_below
      integer :: status, i
      resolved = .true.
      status = STATUS_OK
      associate (t => req%terms, st => req%state)
         if (st%paid) then
            loss = 0.0_dp; hit = 0.0_dp
         else if (t%fixing_time <= 0.0_dp) then
            if (.not. st%has_final_levels) error stop 'require observed final levels after fixing'
            terminal_hit = any(st%final_levels <= t%barriers)
            unresolved = t%monitoring == MONITORING_SYNCHRONIZED .and. st%touch == TOUCH_UNRESOLVED .and. .not. terminal_hit
            if (unresolved) then
               hit = nan()
            else
               hit = merge(1.0_dp, 0.0_dp, terminal_hit .or. (t%monitoring == MONITORING_SYNCHRONIZED .and. &
                                                              st%touch == TOUCH_HIT))
            end if
            shortfall = t%loss_at_touch(reshape(st%final_levels, [1, size(st%final_levels)]))
            if (shortfall(1) == 0.0_dp) then
               loss = 0.0_dp
            else
               loss = hit*shortfall(1)
            end if
            if (unresolved .and. shortfall(1) > 0.0_dp) then
               status = STATUS_UNRESOLVED_HISTORY
            else
               status = STATUS_FIXED
            end if
         else
            any_below = .false.
            if (present(model)) then
               spots = model%spots()
               do i = 1, size(t%asset_ids)
                  if (spots(asset_index(model, t%asset_ids(i))) <= t%barriers(i)) any_below = .true.
               end do
            end if
            if (t%monitoring == MONITORING_SYNCHRONIZED .and. st%touch == TOUCH_UNRESOLVED .and. &
                (.not. present(model) .or. .not. any_below)) then
               loss = nan(); hit = nan(); status = STATUS_UNRESOLVED_HISTORY
            else
               resolved = .false.
               return
            end if
         end if
         df_face = req%discount_factor*t%face
         value%redemption_pv = merge(0.0_dp, df_face*(1.0_dp - loss), st%paid)
         value%coupon_pv = merge(0.0_dp, df_face*req%coupon, st%paid)
         if (st%paid) value%redemption_pv = 0.0_dp
         err = merge(nan(), 0.0_dp, status == STATUS_UNRESOLVED_HISTORY)
         value%value = value%redemption_pv + value%coupon_pv
         value%standard_error = err
         value%expected_loss = loss
         value%loss_error = err
         value%hit_probability = hit
         value%loss_bounds = [loss, loss]
         value%width_upper_bp = err
         value%monitoring = t%monitoring
         value%status = merge(STATUS_PAID, status, st%paid)
         value%asof = st%asof
         allocate (value%refinement_history(0))
      end associate
   end subroutine resolve_request

   !> collapse indistinguishable perfectly correlated normalized diffusion paths
   subroutine monitor_indices(model, indices, barriers, active, active_barriers)
      type(correlated_local_vol_model_t), intent(in) :: model
      integer, intent(in) :: indices(:)
      real(dp), intent(in) :: barriers(:)
      integer, allocatable, intent(out) :: active(:)
      real(dp), allocatable, intent(out) :: active_barriers(:)
      integer, allocatable :: selected(:)
      real(dp), allocatable :: spots(:)
      integer :: j, k, i, h
      logical :: duplicate
      spots = model%spots()
      allocate (selected(0))
      do j = 1, size(indices)
         i = indices(j)
         duplicate = .false.
         do k = 1, size(selected)
            h = indices(selected(k))
            if (model%correlation(i, h) == 1.0_dp .and. barriers(j)/spots(i) == barriers(selected(k))/spots(h)) then
               associate (a => model%surfaces(i), b => model%surfaces(h))
                  if (same(a%times, b%times) .and. same(a%grid%nodes, b%grid%nodes) .and. &
                      same(reshape(a%values, [size(a%values)]), reshape(b%values, [size(b%values)])) .and. &
                      all(abs(model%forward_levels(:, i)/spots(i) - model%forward_levels(:, h)/spots(h)) <= &
                          1e-14_dp*abs(model%forward_levels(:, h)/spots(h))) .and. &
                      model%fx_vols(i)*model%equity_fx_correlations(i) == model%fx_vols(h)*model%equity_fx_correlations(h)) &
                     duplicate = .true.
               end associate
            end if
            if (duplicate) exit
         end do
         if (.not. duplicate) selected = [selected, j]
      end do
      active = indices(selected)
      active_barriers = barriers(selected)
   contains
      pure logical function same(x, y)
         real(dp), intent(in) :: x(:), y(:)
         same = size(x) == size(y)
         if (same) same = all(x == y)
      end function same
   end subroutine monitor_indices

   !> pathwise (loss_lo, loss_mid, loss_hi, weight_mid, width, pv) on one block
   function block_metrics(paths, req, model) result(metrics)
      type(basket_paths_t), intent(in) :: paths
      type(brc_request_t), intent(in) :: req
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), allocatable :: metrics(:, :)
      real(dp), allocatable :: terminal(:, :), weights(:, :), loss(:), spots(:), active_barriers(:)
      integer, allocatable :: idx(:), active(:)
      logical, allocatable :: eligible(:, :)
      integer :: i, end, n, k
      logical :: any_below
      associate (t => req%terms)
         idx = [(asset_index(model, t%asset_ids(i)), i = 1, size(t%asset_ids))]
         end = findloc(paths%observation_times, t%fixing_time, 1)
         if (end == 0) error stop 'paths must include each requested fixing'
         n = size(paths%assets, 1)
         terminal = paths%assets(:, end, idx)
         allocate (weights(n, 3))
         spots = model%spots()
         any_below = any(spots(idx) <= t%barriers)
         if (t%monitoring == MONITORING_MATURITY) then
            do k = 1, n
               weights(k, :) = merge(1.0_dp, 0.0_dp, any(terminal(k, :) <= t%barriers))
            end do
         else if (req%state%touch == TOUCH_HIT .or. any_below) then
            weights = 1.0_dp
         else
            call monitor_indices(model, idx, t%barriers, active, active_barriers)
            allocate (eligible(end - 1, size(active)))
            eligible = .true.
            weights = barrier_hit_weights(paths%assets, paths%quadratic_variance, active, active_barriers, eligible)
         end if
         loss = t%loss_at_touch(terminal)
         allocate (metrics(n, 6))
         do k = 1, 3
            metrics(:, k) = weights(:, k)*loss
         end do
         metrics(:, 4) = weights(:, 2)
         metrics(:, 5) = metrics(:, 3) - metrics(:, 1)
         metrics(:, 6) = req%discount_factor*t%face*(1.0_dp + req%coupon - metrics(:, 2))
      end associate
   end function block_metrics

   !> one resolution level: block-wise group means merged across blocks
   subroutine price_resolution(requests, model, config, grid, level, values)
      type(brc_request_t), intent(in) :: requests(:)
      type(correlated_local_vol_model_t), intent(in) :: model
      type(brc_config_t), intent(in) :: config
      real(dp), intent(in) :: grid(:)
      integer, intent(in) :: level
      type(brc_value_t), intent(out) :: values(:)
      type(basket_paths_t) :: paths
      real(dp), allocatable :: sums(:, :), means(:, :), moments(:, :), metrics(:, :), group(:)
      real(dp) :: value, m2, delta, upper_bp, se(3)
      integer :: group_size, total, start, count_, block, i, j, g, half, nreq
      integer, parameter :: columns(3) = [2, 6, 5]
      group_size = merge(2, 1, config%mc%antithetic)
      total = config%mc%paths/group_size
      nreq = size(requests)
      allocate (sums(nreq, 3), means(nreq, 3), moments(nreq, 3))
      sums = 0.0_dp; means = 0.0_dp; moments = 0.0_dp
      block = 0
      do start = 0, total - 1, config%groups_per_block
         count_ = min(config%groups_per_block, total - start)
         paths = basket_simulate_block(model, grid, config%mc, block, count_*group_size, level, start)
         do i = 1, nreq
            metrics = block_metrics(paths, requests(i), model)
            sums(i, :) = sums(i, :) + sum(metrics(:, [1, 3, 4]), dim=1)/group_size
            do j = 1, 3
               ! group means: antithetic partners k and k + count are one group
               allocate (group(count_))
               half = count_
               do g = 1, count_
                  if (group_size == 2) then
                     group(g) = 0.5_dp*(metrics(g, columns(j)) + metrics(g + half, columns(j)))
                  else
                     group(g) = metrics(g, columns(j))
                  end if
               end do
               value = sum(group)/count_
               m2 = sum((group - value)**2)
               delta = value - means(i, j)
               moments(i, j) = moments(i, j) + m2 + delta**2*real(start, dp)*count_/real(start + count_, dp)
               means(i, j) = means(i, j) + delta*count_/real(start + count_, dp)
               deallocate (group)
            end do
         end do
         block = block + 1
      end do
      do i = 1, nreq
         do j = 1, 3
            se(j) = merge(sqrt(moments(i, j)/(real(total, dp)*(total - 1))), nan(), total > 1)
         end do
         upper_bp = 1e4_dp*(means(i, 3) + 1.6448536269514722_dp*se(3))
         values(i)%coupon_pv = requests(i)%discount_factor*requests(i)%terms%face*requests(i)%coupon
         values(i)%value = means(i, 2)
         values(i)%redemption_pv = means(i, 2) - values(i)%coupon_pv
         values(i)%standard_error = se(2)
         values(i)%expected_loss = means(i, 1)
         values(i)%loss_error = se(1)
         values(i)%hit_probability = sums(i, 3)/total
         values(i)%loss_bounds = [sums(i, 1)/total, sums(i, 2)/total]
         values(i)%width_upper_bp = upper_bp
         values(i)%monitoring = requests(i)%terms%monitoring
         values(i)%status = merge(STATUS_OK, STATUS_DEPENDENCE_TOLERANCE_EXCEEDED, upper_bp <= config%dependence_budget_bp)
         values(i)%refinement = level
         values(i)%n_groups = total
         values(i)%asof = model%asof
         values(i)%seed = config%mc%seed
         values(i)%steps_per_year = config%mc%steps_per_year*2**level
      end do
   end subroutine price_resolution

   !> mark ordered fixed coupons on a shared basket under their individual discounts
   function value_brc_batch(requests, model, config) result(values)
      type(brc_request_t), intent(in) :: requests(:)
      type(correlated_local_vol_model_t), intent(in), optional :: model
      type(brc_config_t), intent(in), optional :: config
      type(brc_value_t), allocatable :: values(:)
      type(brc_config_t) :: cfg
      type(brc_value_t), allocatable :: estimates(:)
      real(dp), allocatable :: grid(:), fixings(:)
      integer, allocatable :: live(:)
      logical :: resolved
      integer :: i, level, k
      if (present(config)) cfg = config
      if (cfg%groups_per_block < 1) error stop 'groups_per_block must be positive'
      if (.not. (0 <= cfg%initial_refinement .and. cfg%initial_refinement <= cfg%max_refinement .and. &
                 cfg%max_refinement <= 8)) error stop 'invalid refinement limits'
      if (.not. is_finite(cfg%dependence_budget_bp) .or. cfg%dependence_budget_bp < 0.0_dp) &
         error stop 'invalid dependence budget'
      if (cfg%mc%paths/merge(2, 1, cfg%mc%antithetic) < 2) error stop 'at least two independent groups required'
      allocate (values(size(requests)), live(0))
      do i = 1, size(requests)
         call validate_request(requests(i), model)
         call resolve_request(requests(i), model, values(i), resolved)
         if (.not. resolved) live = [live, i]
      end do
      if (size(live) == 0) return
      if (.not. present(model)) error stop 'a live stochastic BRC requires a market model'
      fixings = [(requests(live(k))%terms%fixing_time, k = 1, size(live))]
      grid = monitoring_grid(model, fixings, cfg%mc%steps_per_year)
      do i = 1, size(live)
         allocate (values(live(i))%refinement_history(0))
      end do
      do level = cfg%initial_refinement, cfg%max_refinement
         allocate (estimates(size(live)))
         call price_resolution(requests(live), model, cfg, grid, level, estimates)
         do k = 1, size(live)
            estimates(k)%refinement_history = [values(live(k))%refinement_history, estimates(k)%width_upper_bp]
            values(live(k)) = estimates(k)
         end do
         deallocate (estimates)
         live = pack(live, [(values(live(k))%status /= STATUS_OK, k = 1, size(live))])
         if (size(live) == 0) exit
      end do
   end function value_brc_batch

   !> mark one fixed maturity coupon
   function value_brc(terms, state, model, coupon, discount_factor, discount_currency, config) result(v)
      type(brc_terms_t), intent(in) :: terms
      type(brc_state_t), intent(in) :: state
      type(correlated_local_vol_model_t), intent(in), optional :: model
      real(dp), intent(in) :: coupon, discount_factor
      character(len=*), intent(in) :: discount_currency
      type(brc_config_t), intent(in), optional :: config
      type(brc_value_t) :: v
      type(brc_request_t) :: req(1)
      type(brc_value_t), allocatable :: vs(:)
      req(1) = brc_request_t(terms=terms, state=state, coupon=coupon, discount_factor=discount_factor, &
                             discount_currency=discount_currency)
      vs = value_brc_batch(req, model, config)
      v = vs(1)
   end function value_brc

   !> par maturity coupon from expected loss for an issue struck at current spots
   function quote_brc_coupon(terms, model, discount_factor, discount_currency, config) result(q)
      type(brc_terms_t), intent(in) :: terms
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: discount_factor
      character(len=*), intent(in) :: discount_currency
      type(brc_config_t), intent(in), optional :: config
      type(brc_quote_t) :: q
      type(brc_state_t) :: state
      real(dp), allocatable :: spots(:)
      real(dp) :: funding
      integer :: i
      spots = model%spots()
      if (terms%fixing_time <= 0.0_dp) error stop 'par quote requires future fixing and original fixings at current spots'
      do i = 1, size(terms%asset_ids)
         if (abs(terms%fixings(i) - spots(asset_index(model, terms%asset_ids(i)))) > &
             1e-12_dp*abs(spots(asset_index(model, terms%asset_ids(i))))) &
            error stop 'par quote requires future fixing and original fixings at current spots'
      end do
      state%asof = model%asof
      state%touch = TOUCH_CLEAR
      q%valuation = value_brc(terms, state, model, 0.0_dp, discount_factor, discount_currency, config)
      funding = 1.0_dp/discount_factor - 1.0_dp
      q%coupon = funding + q%valuation%expected_loss
      q%standard_error = q%valuation%loss_error
      q%coupon_bounds = funding + q%valuation%loss_bounds
   end function quote_brc_coupon

end module svm_product_pricers
