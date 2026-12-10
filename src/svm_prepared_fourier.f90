!> Prepared Fourier grids: caller-owned transform coefficients on an accepted controlled
!> quadrature plan, reused to price new vanilla quotes, initial-state scenarios, the
!> derivative of premiums in the initial state, and forward delta and gamma, with no
!> further transform evaluations. Each query is checked on the stored grid (embedded
!> Gauss-Kronrod resolution and empirical tail tests in its own units); a failed check
!> returns ok = .false. and the caller may request an explicitly refined grid, which
!> evaluates only new frequencies and keeps the cumulative work count.
!>
!> Translates stochvolmodels/pricers/_prepared_fourier.py (with the model-specific quote
!> evaluation of _prepared_logsv.py and PreparedHestonGrid in heston_pricer.py). Models
!> plug in through prepared_model_t: affine coefficients per expiry and frequency, and
!> the state basis giving log M = coefficients . basis(state).
!>
!> A query's fourier_overrides_t changes only the premium tolerances it allocates
!> (price_atol or price_atol_quotes, price_rtol, time_values), as Python merges only the keys
!> of its fourier dict into the preparation defaults. Errors are returned through ok/msg.
!>
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_prepared_fourier
   use svm_kinds, only: dp, iu, is_finite
   use svm_utils, only: vec_t, cvec_t, searchsorted_left
   use svm_option_chain, only: option_chain_t
   use svm_fourier_quadrature, only: chain_transform_t, fourier_settings_t, fourier_plan_t, &
                                     quadrature_diagnostics_t, integrate_vanilla_chain, premium_budget, &
                                     QTY_PRICE, QTY_STATE, QTY_DELTA, QTY_GAMMA
   implicit none
   private

   public :: QTY_PRICE, QTY_STATE, QTY_DELTA, QTY_GAMMA

   !> model hooks of a prepared grid
   type, abstract, public :: prepared_model_t
   contains
      !> coefficients(e, j, k): term k of the expansion at expiry ttms(e) and contour point phi(j)
      procedure(coefficients_iface), deferred :: coefficients
      !> log M = sum_k c_k basis_k(state) and d(log M)/d(state) = sum_k c_k dbasis_k(state)
      procedure(basis_iface), deferred :: state_basis
   end type prepared_model_t

   abstract interface
      subroutine coefficients_iface(self, phi, ttms, values, ok, msg)
         import :: prepared_model_t, dp
         class(prepared_model_t), intent(inout) :: self
         complex(dp), intent(in) :: phi(:)
         real(dp), intent(in) :: ttms(:)
         complex(dp), allocatable, intent(out) :: values(:, :, :)
         logical, intent(out) :: ok
         character(len=:), allocatable, intent(out) :: msg
      end subroutine coefficients_iface
      subroutine basis_iface(self, state, n_terms, basis, dbasis)
         import :: prepared_model_t, dp
         class(prepared_model_t), intent(in) :: self
         real(dp), intent(in) :: state
         integer, intent(in) :: n_terms
         complex(dp), intent(out) :: basis(n_terms), dbasis(n_terms)
      end subroutine basis_iface
   end interface

   !> one certified (or requested) quote row: one maturity, one output quantity, one state
   type, public :: prepared_quote_t
      integer :: expiry = 0             !< index into the prepared maturities
      integer :: quantity = QTY_PRICE
      real(dp) :: forward = 0.0_dp, discount = 1.0_dp, state = 0.0_dp
      real(dp), allocatable :: strikes(:), budget(:)
      character(len=2), allocatable :: types(:)
      !> strike-aligned tolerance inputs of a premium row (for queries reusing them)
      real(dp), allocatable :: atol_quotes(:), time_values(:)
   end type prepared_quote_t

   !> premium tolerance overrides of a query (Python fourier={...} keys): only allocated
   !> components replace the preparation defaults; price_atol_quotes and time_values hold one
   !> strike-aligned vector per query maturity
   type, public :: fourier_overrides_t
      real(dp), allocatable :: price_atol, price_rtol
      type(vec_t), allocatable :: price_atol_quotes(:), time_values(:)
   end type fourier_overrides_t

   !> reusable handle: fixed dynamics, measure and maturities; samples(e, j, k) are the
   !> coefficients at expiry e and plan node j
   type, public :: prepared_fourier_grid_t
      class(prepared_model_t), allocatable :: model
      real(dp), allocatable :: ttms(:)
      logical :: is_spot_measure = .true.
      logical :: nonnegative_state = .false.
      integer :: seed_panels = 9
      integer :: n_terms = 0
      real(dp) :: state0 = 0.0_dp            !< preparation state (sigma0 or v0)
      type(fourier_settings_t) :: controls   !< preparation settings: work limits and default tolerances
      type(prepared_quote_t), allocatable :: quotes(:)
      type(fourier_plan_t) :: plan
      complex(dp), allocatable :: samples(:, :, :)
      type(quadrature_diagnostics_t) :: diagnostics
   contains
      procedure :: prepare => grid_prepare
      procedure :: price_chain => grid_price_chain
      procedure :: state_sensitivity => grid_state_sensitivity
      procedure :: forward_greeks => grid_forward_greeks
      procedure :: refined_for => grid_refined_for
   end type prepared_fourier_grid_t

   !> transform callback of the quadrature: rows evaluated from cached coefficient columns
   type, extends(chain_transform_t) :: grid_sampler_t
      class(prepared_model_t), allocatable :: model
      real(dp), allocatable :: ttms(:)
      type(prepared_quote_t), allocatable :: rows(:)
      integer :: n_terms = 0
      logical :: allow_new = .true.
      real(dp), allocatable :: cache_u(:)              !< increasing frequencies
      complex(dp), allocatable :: cache_v(:, :, :)     !< (expiry, frequency, term)
   contains
      procedure :: log_mgfs => sampler_log_mgfs
   end type grid_sampler_t

contains

   !> row values: log M for premiums, or the differentiated half-contour numerator
   function evaluate_row(model, row, coefficients, u) result(values)
      class(prepared_model_t), intent(in) :: model
      type(prepared_quote_t), intent(in) :: row
      complex(dp), intent(in) :: coefficients(:, :)   ! (n_phi, n_terms)
      real(dp), intent(in) :: u(:)
      complex(dp) :: values(size(u))
      complex(dp) :: basis(size(coefficients, 2)), dbasis(size(coefficients, 2))
      complex(dp) :: log_mgf(size(u))
      call model%state_basis(row%state, size(coefficients, 2), basis, dbasis)
      log_mgf = matmul(coefficients, basis)
      select case (row%quantity)
      case (QTY_STATE)
         values = exp(log_mgf)*matmul(coefficients, dbasis)
      case (QTY_DELTA)
         values = exp(log_mgf)*(0.5_dp - iu*u)
      case (QTY_GAMMA)
         values = -exp(log_mgf)*(u**2 + 0.25_dp)
      case default
         values = log_mgf
      end select
   end function evaluate_row

   subroutine sampler_log_mgfs(self, phi, values, ok, msg)
      class(grid_sampler_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp) :: u(size(phi))
      integer :: idx(size(phi)), j, r, nm, n_exp
      logical :: missing(size(phi))
      complex(dp), allocatable :: new_values(:, :, :), coeffs(:, :)
      ok = .true.
      msg = ''
      u = aimag(phi)
      n_exp = size(self%ttms)
      if (.not. allocated(self%cache_u)) then
         allocate (self%cache_u(0), self%cache_v(n_exp, 0, self%n_terms))
      end if
      call lookup()
      nm = count(missing)
      if (nm > 0) then
         if (.not. self%allow_new) then
            ok = .false.
            msg = 'prepared grid has no saved coefficients at a requested frequency'
            return
         end if
         call self%model%coefficients(pack(phi, missing), self%ttms, new_values, ok, msg)
         if (.not. ok) return
         if (size(new_values, 1) /= n_exp .or. size(new_values, 2) /= nm .or. size(new_values, 3) /= self%n_terms) &
            error stop 'unexpected transform sample shape for the requested frequencies'
         call insert(pack(u, missing), new_values)
         call lookup()
      end if
      allocate (values(size(self%rows), size(phi)))
      allocate (coeffs(size(phi), self%n_terms))
      do r = 1, size(self%rows)
         do j = 1, size(phi)
            coeffs(j, :) = self%cache_v(self%rows(r)%expiry, idx(j), :)
         end do
         values(r, :) = evaluate_row(self%model, self%rows(r), coeffs, u)
      end do
   contains
      subroutine lookup()
         integer :: k
         do j = 1, size(u)
            k = searchsorted_left(self%cache_u, u(j))
            missing(j) = .true.
            idx(j) = 0
            if (k <= size(self%cache_u)) then
               if (self%cache_u(k) == u(j)) then
                  missing(j) = .false.
                  idx(j) = k
               end if
            end if
         end do
      end subroutine lookup
      !> merge new frequencies (any order) into the increasing cache
      subroutine insert(unew, vnew)
         real(dp), intent(in) :: unew(:)
         complex(dp), intent(in) :: vnew(:, :, :)
         real(dp), allocatable :: mu(:)
         complex(dp), allocatable :: mv(:, :, :)
         integer :: order(size(unew)), i, a, b, n, k, t
         order = [(i, i=1, size(unew))]
         ! insertion sort of the batch (already increasing for panel-major nodes)
         do i = 2, size(unew)
            k = order(i)
            t = i - 1
            do while (t >= 1)
               if (unew(order(t)) <= unew(k)) exit
               order(t + 1) = order(t)
               t = t - 1
            end do
            order(t + 1) = k
         end do
         n = size(self%cache_u) + size(unew)
         allocate (mu(n), mv(n_exp, n, self%n_terms))
         a = 1; b = 1
         do i = 1, n
            if (b > size(unew)) then
               mu(i) = self%cache_u(a); mv(:, i, :) = self%cache_v(:, a, :); a = a + 1
            else if (a > size(self%cache_u)) then
               mu(i) = unew(order(b)); mv(:, i, :) = vnew(:, order(b), :); b = b + 1
            else if (self%cache_u(a) <= unew(order(b))) then
               mu(i) = self%cache_u(a); mv(:, i, :) = self%cache_v(:, a, :); a = a + 1
            else
               mu(i) = unew(order(b)); mv(:, i, :) = vnew(:, order(b), :); b = b + 1
            end if
         end do
         call move_alloc(mu, self%cache_u)
         call move_alloc(mv, self%cache_v)
      end subroutine insert
   end subroutine sampler_log_mgfs

   !> premium row of the chain slice i at prepared expiry e with the given tolerances
   function make_row(e, forward, discount, strikes, types, state, quantity, price_atol, price_rtol, &
                     atol_quotes, time_values) result(row)
      integer, intent(in) :: e, quantity
      real(dp), intent(in) :: forward, discount, strikes(:), state, price_atol, price_rtol
      character(len=*), intent(in) :: types(:)
      real(dp), intent(in), optional :: atol_quotes(:), time_values(:)
      type(prepared_quote_t) :: row
      row%expiry = e
      row%quantity = quantity
      row%forward = forward
      row%discount = discount
      row%state = state
      row%strikes = strikes
      allocate (row%types(size(types)))
      row%types = types
      if (present(atol_quotes)) row%atol_quotes = atol_quotes
      if (present(time_values)) row%time_values = time_values
      if (allocated(row%atol_quotes)) then
         if (allocated(row%time_values)) then
            row%budget = premium_budget(size(strikes), price_atol, price_rtol, row%atol_quotes, row%time_values)
         else
            row%budget = premium_budget(size(strikes), price_atol, price_rtol, row%atol_quotes)
         end if
      else if (allocated(row%time_values)) then
         row%budget = premium_budget(size(strikes), price_atol, price_rtol, time_values=row%time_values)
      else
         row%budget = premium_budget(size(strikes), price_atol, price_rtol)
      end if
   end function make_row

   !> same maturity, payoff inputs and strike order
   logical function rows_match(a, b)
      type(prepared_quote_t), intent(in) :: a, b
      rows_match = .false.
      if (a%expiry /= b%expiry .or. a%forward /= b%forward .or. a%discount /= b%discount) return
      if (size(a%strikes) /= size(b%strikes)) return
      if (any(a%strikes /= b%strikes)) return
      if (any(a%types /= b%types)) return
      rows_match = .true.
   end function rows_match

   !> an identical output has already passed an equal or tighter budget
   logical function covered_by(row, rows)
      type(prepared_quote_t), intent(in) :: row, rows(:)
      integer :: i
      covered_by = .false.
      do i = 1, size(rows)
         if (rows(i)%state /= row%state .or. rows(i)%quantity /= row%quantity) cycle
         if (.not. rows_match(rows(i), row)) cycle
         if (all(rows(i)%budget <= row%budget)) then
            covered_by = .true.
            return
         end if
      end do
   end function covered_by

   !> run the chain quadrature for the rows: build mode samples missing frequencies through the
   !> model (reusing a previous grid's coefficients); query mode values rows on the stored plan
   subroutine integrate_rows(grid, rows, plan, values, diag, ok, msg, fixed, previous, cache)
      type(prepared_fourier_grid_t), intent(in) :: grid
      type(prepared_quote_t), intent(in) :: rows(:)
      type(fourier_plan_t), intent(out) :: plan
      type(vec_t), allocatable, intent(out) :: values(:)
      type(quadrature_diagnostics_t), intent(out) :: diag
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      logical, intent(in) :: fixed
      logical, intent(in) :: previous
      type(grid_sampler_t), intent(out) :: cache
      type(vec_t) :: strikes(size(rows)), budgets(size(rows))
      type(cvec_t) :: types(size(rows))
      real(dp) :: ttms(size(rows)), forwards(size(rows)), discounts(size(rows))
      integer :: quantities(size(rows)), r
      do r = 1, size(rows)
         ttms(r) = grid%ttms(rows(r)%expiry)
         forwards(r) = rows(r)%forward
         discounts(r) = rows(r)%discount
         strikes(r)%v = rows(r)%strikes
         allocate (types(r)%v(size(rows(r)%types)))
         types(r)%v = rows(r)%types
         budgets(r)%v = rows(r)%budget
         quantities(r) = rows(r)%quantity
      end do
      allocate (cache%model, source=grid%model)
      cache%ttms = grid%ttms
      cache%rows = rows
      cache%n_terms = grid%n_terms
      cache%allow_new = .not. fixed
      if (fixed .or. previous) then
         cache%cache_u = grid%plan%nodes
         cache%cache_v = grid%samples
      end if
      if (fixed) then
         call integrate_vanilla_chain(cache, ttms, forwards, discounts, strikes, types, grid%is_spot_measure, &
                                      [grid%controls], plan, values, diag, ok, msg, seed_panels=grid%seed_panels, &
                                      quantities=quantities, budgets=budgets, fixed_plan=grid%plan, &
                                      initial_refinements=grid%diagnostics%refinements, &
                                      discarded_evaluations=grid%diagnostics%evaluations - grid%plan%n_nodes())
      else if (previous) then
         call integrate_vanilla_chain(cache, ttms, forwards, discounts, strikes, types, grid%is_spot_measure, &
                                      [grid%controls], plan, values, diag, ok, msg, seed_panels=grid%seed_panels, &
                                      quantities=quantities, budgets=budgets, initial_edges=grid%plan%edges, &
                                      initial_refinements=grid%diagnostics%refinements, &
                                      discarded_evaluations=grid%diagnostics%evaluations - grid%plan%n_nodes())
      else
         call integrate_vanilla_chain(cache, ttms, forwards, discounts, strikes, types, grid%is_spot_measure, &
                                      [grid%controls], plan, values, diag, ok, msg, seed_panels=grid%seed_panels, &
                                      quantities=quantities, budgets=budgets)
      end if
   end subroutine integrate_rows

   !> accept a plan for the grid's rows and keep the coefficients at its nodes (_build)
   subroutine build(grid, rows, previous, ok, msg)
      type(prepared_fourier_grid_t), intent(inout) :: grid
      type(prepared_quote_t), intent(in) :: rows(:)
      logical, intent(in) :: previous
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_plan_t) :: plan
      type(vec_t), allocatable :: values(:)
      type(quadrature_diagnostics_t) :: diag
      type(grid_sampler_t) :: cache
      integer :: j, k
      call integrate_rows(grid, rows, plan, values, diag, ok, msg, .false., previous, cache)
      if (.not. ok) return
      grid%quotes = rows
      grid%diagnostics = diag
      if (previous) then
         if (size(plan%edges) == size(grid%plan%edges)) then
            if (all(plan%edges == grid%plan%edges)) return
         end if
      end if
      grid%plan = plan
      if (allocated(grid%samples)) deallocate (grid%samples)
      allocate (grid%samples(size(grid%ttms), plan%n_nodes(), grid%n_terms))
      do j = 1, plan%n_nodes()
         k = searchsorted_left(cache%cache_u, plan%nodes(j))
         if (k > size(cache%cache_u)) error stop 'prepared grid: plan node missing from the coefficient cache'
         if (cache%cache_u(k) /= plan%nodes(j)) error stop 'prepared grid: plan node missing from the coefficient cache'
         grid%samples(:, j, :) = cache%cache_v(:, k, :)
      end do
   end subroutine build

   !> check the seed quotes and build the handle (_PreparedFourierGrid._prepare_grid); the
   !> model wrappers (logsv_prepare_fourier, heston_prepare_fourier) call this
   subroutine grid_prepare(self, model, chain, is_spot_measure, controls, state, n_terms, seed_panels, ok, msg, &
                           nonnegative_state)
      class(prepared_fourier_grid_t), intent(out) :: self
      class(prepared_model_t), intent(in) :: model
      type(option_chain_t), intent(in) :: chain
      logical, intent(in) :: is_spot_measure
      type(fourier_settings_t), intent(in) :: controls
      real(dp), intent(in) :: state
      integer, intent(in) :: n_terms, seed_panels
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      logical, intent(in), optional :: nonnegative_state
      type(prepared_quote_t), allocatable :: rows(:)
      integer :: i, n
      ok = .true.
      msg = ''
      n = size(chain%ttms)
      if (n == 0) then
         ok = .false.; msg = 'preparation requires increasing maturities'; return
      end if
      if (n > 1) then
         if (any(chain%ttms(2:) - chain%ttms(:n - 1) <= 0.0_dp)) then
            ok = .false.; msg = 'preparation requires increasing maturities'; return
         end if
      end if
      allocate (self%model, source=model)
      self%ttms = chain%ttms
      self%is_spot_measure = is_spot_measure
      self%controls = controls
      self%state0 = state
      self%n_terms = n_terms
      self%seed_panels = seed_panels
      if (present(nonnegative_state)) self%nonnegative_state = nonnegative_state
      if (.not. state_ok(self, state)) then
         ok = .false.; msg = 'the initial state must be finite (and nonnegative for LogSV sigma0)'; return
      end if
      allocate (rows(n))
      do i = 1, n
         rows(i) = settings_row(controls, i, i, chain%forwards(i), chain%discfactors(i), chain%strikes_ttms(i)%v, &
                                chain%optiontypes_ttms(i)%v, state, QTY_PRICE)
      end do
      call build(self, rows, .false., ok, msg)
   end subroutine grid_prepare

   !> a row whose tolerances are the settings of expiry slot i (vanilla_settings_by_expiry)
   function settings_row(st, i, e, forward, discount, strikes, types, state, quantity) result(row)
      type(fourier_settings_t), intent(in) :: st
      integer, intent(in) :: i, e, quantity
      real(dp), intent(in) :: forward, discount, strikes(:), state
      character(len=*), intent(in) :: types(:)
      type(prepared_quote_t) :: row
      if (allocated(st%price_atol_quotes) .and. allocated(st%time_values)) then
         row = make_row(e, forward, discount, strikes, types, state, quantity, st%price_atol, st%price_rtol, &
                        st%price_atol_quotes(i)%v, st%time_values(i)%v)
      else if (allocated(st%price_atol_quotes)) then
         row = make_row(e, forward, discount, strikes, types, state, quantity, st%price_atol, st%price_rtol, &
                        atol_quotes=st%price_atol_quotes(i)%v)
      else if (allocated(st%time_values)) then
         row = make_row(e, forward, discount, strikes, types, state, quantity, st%price_atol, st%price_rtol, &
                        time_values=st%time_values(i)%v)
      else
         row = make_row(e, forward, discount, strikes, types, state, quantity, st%price_atol, st%price_rtol)
      end if
   end function settings_row

   logical function state_ok(self, state)
      type(prepared_fourier_grid_t), intent(in) :: self
      real(dp), intent(in) :: state
      state_ok = is_finite(state)
      if (self%nonnegative_state .and. state < 0.0_dp) state_ok = .false.
   end function state_ok

   !> index of a prepared maturity, 0 if it was not prepared
   integer function expiry_index(self, ttm)
      type(prepared_fourier_grid_t), intent(in) :: self
      real(dp), intent(in) :: ttm
      integer :: i
      expiry_index = 0
      i = searchsorted_left(self%ttms, ttm)
      if (i <= size(self%ttms)) then
         if (self%ttms(i) == ttm) expiry_index = i
      end if
   end function expiry_index

   !> premium rows for the quotes (_quote_requests): the preparation defaults (unless
   !> use_defaults is false) updated with the allocated overrides; strike-aligned defaults are
   !> taken from an identical prepared row
   subroutine quote_requests(self, quotes, state, rows, ok, msg, overrides, use_defaults)
      type(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      real(dp), intent(in) :: state
      type(prepared_quote_t), allocatable, intent(out) :: rows(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_overrides_t), intent(in), optional :: overrides
      logical, intent(in), optional :: use_defaults
      type(prepared_quote_t) :: probe
      type(fourier_settings_t) :: st, dflt
      integer :: i, e, j, orig
      logical :: defaults, atol_aligned, tv_aligned
      character(len=40) :: buf
      ok = .true.
      msg = ''
      defaults = .true.
      if (present(use_defaults)) defaults = use_defaults
      if (size(quotes%ttms) == 0) then
         ok = .false.; msg = 'supply at least one prepared maturity'; return
      end if
      if (present(overrides)) then
         if (allocated(overrides%price_atol_quotes)) then
            if (size(overrides%price_atol_quotes) /= size(quotes%ttms)) then
               ok = .false.; msg = 'price_atol_quotes needs one vector per maturity'; return
            end if
         end if
         if (allocated(overrides%time_values)) then
            if (size(overrides%time_values) /= size(quotes%ttms)) then
               ok = .false.; msg = 'time_values needs one vector per maturity'; return
            end if
         end if
      end if
      allocate (rows(size(quotes%ttms)))
      do i = 1, size(quotes%ttms)
         e = expiry_index(self, quotes%ttms(i))
         if (e == 0) then
            write (buf, '(g0)') quotes%ttms(i)
            ok = .false.; msg = 'maturity '//trim(buf)//' was not prepared'; return
         end if
         ! defaults
         if (allocated(st%price_atol_quotes)) deallocate (st%price_atol_quotes)
         if (allocated(st%time_values)) deallocate (st%time_values)
         if (defaults) then
            st%price_atol = self%controls%price_atol
            st%price_rtol = self%controls%price_rtol
            atol_aligned = allocated(self%controls%price_atol_quotes)
            tv_aligned = allocated(self%controls%time_values)
         else
            st%price_atol = dflt%price_atol
            st%price_rtol = 0.0_dp
            atol_aligned = .false.
            tv_aligned = .false.
         end if
         ! overrides of the given keys
         if (present(overrides)) then
            if (allocated(overrides%price_atol)) then
               st%price_atol = overrides%price_atol
               atol_aligned = .false.
            end if
            if (allocated(overrides%price_atol_quotes)) then
               allocate (st%price_atol_quotes(1))
               st%price_atol_quotes(1)%v = overrides%price_atol_quotes(i)%v
               atol_aligned = .false.
            end if
            if (allocated(overrides%price_rtol)) st%price_rtol = overrides%price_rtol
            if (allocated(overrides%time_values)) then
               allocate (st%time_values(1))
               st%time_values(1)%v = overrides%time_values(i)%v
               tv_aligned = .false.
            end if
         end if
         if (tv_aligned .and. st%price_rtol == 0.0_dp) tv_aligned = .false.
         ! strike-aligned defaults need an identical prepared row
         if (atol_aligned .or. tv_aligned) then
            probe = make_row(e, quotes%forwards(i), quotes%discfactors(i), quotes%strikes_ttms(i)%v, &
                             quotes%optiontypes_ttms(i)%v, state, QTY_PRICE, 1.0_dp, 0.0_dp)
            orig = 0
            do j = 1, size(self%quotes)
               if (self%quotes(j)%quantity == QTY_PRICE .and. rows_match(self%quotes(j), probe)) then
                  orig = j
                  exit
               end if
            end do
            if (atol_aligned) then
               if (orig == 0) then
                  ok = .false.; msg = 'supply strike-aligned price_atol for the new quotes'; return
               end if
               if (.not. allocated(self%quotes(orig)%atol_quotes)) then
                  ok = .false.; msg = 'supply strike-aligned price_atol for the new quotes'; return
               end if
               allocate (st%price_atol_quotes(1))
               st%price_atol_quotes(1)%v = self%quotes(orig)%atol_quotes
            end if
            if (tv_aligned) then
               if (orig == 0) then
                  ok = .false.; msg = 'supply strike-aligned time_values for the new quotes'; return
               end if
               if (.not. allocated(self%quotes(orig)%time_values)) then
                  ok = .false.; msg = 'supply strike-aligned time_values for the new quotes'; return
               end if
               allocate (st%time_values(1))
               st%time_values(1)%v = self%quotes(orig)%time_values
            end if
         end if
         if (st%price_rtol /= 0.0_dp .and. .not. allocated(st%time_values)) then
            ok = .false.; msg = 'relative tolerance needs a time value per strike'; return
         end if
         rows(i) = settings_row(st, 1, e, quotes%forwards(i), quotes%discfactors(i), quotes%strikes_ttms(i)%v, &
                                quotes%optiontypes_ttms(i)%v, state, QTY_PRICE)
      end do
   end subroutine quote_requests

   !> derivative rows with their own positive scalar tolerance (_sensitivity_requests)
   subroutine sensitivity_requests(self, quotes, state, quantity, atol, name, rows, ok, msg)
      type(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      real(dp), intent(in) :: state, atol
      integer, intent(in) :: quantity
      character(len=*), intent(in) :: name
      type(prepared_quote_t), allocatable, intent(out) :: rows(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_overrides_t) :: ov
      integer :: i
      if (.not. is_finite(atol) .or. atol <= 0.0_dp) then
         ok = .false.; msg = name//' must be a strictly positive finite scalar'; return
      end if
      ov%price_atol = atol
      call quote_requests(self, quotes, state, rows, ok, msg, ov, use_defaults=.false.)
      if (.not. ok) return
      do i = 1, size(rows)
         rows(i)%quantity = quantity
         if (allocated(rows(i)%atol_quotes)) deallocate (rows(i)%atol_quotes)
         if (allocated(rows(i)%time_values)) deallocate (rows(i)%time_values)
      end do
   end subroutine sensitivity_requests

   !> value rows on the stored plan without sampling new frequencies (_query)
   subroutine query(self, rows, values, ok, msg)
      type(prepared_fourier_grid_t), intent(in) :: self
      type(prepared_quote_t), intent(in) :: rows(:)
      type(vec_t), allocatable, intent(out) :: values(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(fourier_plan_t) :: plan
      type(quadrature_diagnostics_t) :: diag
      type(grid_sampler_t) :: cache
      call integrate_rows(self, rows, plan, values, diag, ok, msg, .true., .false., cache)
   end subroutine query

   real(dp) function chosen_state(self, state)
      type(prepared_fourier_grid_t), intent(in) :: self
      real(dp), intent(in), optional :: state
      chosen_state = self%state0
      if (present(state)) chosen_state = state
   end function chosen_state

   !> discounted premiums of new quotes at prepared maturities with no transform evaluations.
   !> state: initial volatility (LogSV sigma0) or variance (Heston v0), default the preparation
   !> state. fourier: premium tolerance overrides merged into the preparation defaults.
   !> A failed resolution or tail check returns ok = .false.; use refined_for.
   subroutine grid_price_chain(self, quotes, prices, ok, msg, state, fourier)
      class(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      type(vec_t), allocatable, intent(out) :: prices(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: state
      type(fourier_overrides_t), intent(in), optional :: fourier
      type(prepared_quote_t), allocatable :: rows(:)
      real(dp) :: s
      s = chosen_state(self, state)
      if (.not. state_ok(self, s)) then
         ok = .false.; msg = 'the initial state must be finite (and nonnegative for LogSV sigma0)'; return
      end if
      call quote_requests(self, quotes, s, rows, ok, msg, fourier)
      if (.not. ok) return
      call query(self, rows, prices, ok, msg)
   end subroutine grid_price_chain

   !> d(discounted premium)/d(state) at fixed forwards and dynamics (sigma0_sensitivity,
   !> v0_sensitivity) with absolute tolerance atol (default 1e-6) per unit state
   subroutine grid_state_sensitivity(self, quotes, values, ok, msg, state, atol)
      class(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      type(vec_t), allocatable, intent(out) :: values(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: state, atol
      type(prepared_quote_t), allocatable :: rows(:)
      real(dp) :: s, tol
      s = chosen_state(self, state)
      tol = 1.0e-6_dp
      if (present(atol)) tol = atol
      if (.not. state_ok(self, s)) then
         ok = .false.; msg = 'the initial state must be finite (and nonnegative for LogSV sigma0)'; return
      end if
      call sensitivity_requests(self, quotes, s, QTY_STATE, tol, 'atol', rows, ok, msg)
      if (.not. ok) return
      call query(self, rows, values, ok, msg)
   end subroutine grid_state_sensitivity

   !> forward delta and gamma of the discounted premiums, strike, discount, state and dynamics
   !> fixed; tolerances in premium per forward unit and per squared forward unit (default 1e-6)
   subroutine grid_forward_greeks(self, quotes, deltas, gammas, ok, msg, state, delta_atol, gamma_atol)
      class(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      type(vec_t), allocatable, intent(out) :: deltas(:), gammas(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: state, delta_atol, gamma_atol
      type(prepared_quote_t), allocatable :: drows(:), grows(:)
      type(vec_t), allocatable :: values(:)
      real(dp) :: s, dtol, gtol
      integer :: n
      s = chosen_state(self, state)
      dtol = 1.0e-6_dp; gtol = 1.0e-6_dp
      if (present(delta_atol)) dtol = delta_atol
      if (present(gamma_atol)) gtol = gamma_atol
      if (.not. state_ok(self, s)) then
         ok = .false.; msg = 'the initial state must be finite (and nonnegative for LogSV sigma0)'; return
      end if
      call sensitivity_requests(self, quotes, s, QTY_DELTA, dtol, 'delta_atol', drows, ok, msg)
      if (.not. ok) return
      call sensitivity_requests(self, quotes, s, QTY_GAMMA, gtol, 'gamma_atol', grows, ok, msg)
      if (.not. ok) return
      call query(self, [drows, grows], values, ok, msg)
      if (.not. ok) return
      n = size(drows)
      deltas = values(1:n)
      gammas = values(n + 1:)
   end subroutine grid_forward_greeks

   !> a handle certified for the original and the new quotes within the preparation limits;
   !> only new frequencies are evaluated and self stays usable on failure. sensitivity_atol,
   !> delta_atol and gamma_atol also certify the state derivative and forward greeks.
   subroutine grid_refined_for(self, quotes, refined, ok, msg, state, fourier, sensitivity_atol, delta_atol, &
                               gamma_atol)
      class(prepared_fourier_grid_t), intent(in) :: self
      type(option_chain_t), intent(in) :: quotes
      type(prepared_fourier_grid_t), intent(out) :: refined
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: state, sensitivity_atol, delta_atol, gamma_atol
      type(fourier_overrides_t), intent(in), optional :: fourier
      type(prepared_quote_t), allocatable :: requests(:), extra(:), additional(:)
      real(dp) :: s
      integer :: i
      s = chosen_state(self, state)
      if (.not. state_ok(self, s)) then
         ok = .false.; msg = 'the initial state must be finite (and nonnegative for LogSV sigma0)'; return
      end if
      call quote_requests(self, quotes, s, requests, ok, msg, fourier)
      if (.not. ok) return
      if (present(sensitivity_atol)) then
         call sensitivity_requests(self, quotes, s, QTY_STATE, sensitivity_atol, 'sensitivity_atol', extra, ok, msg)
         if (.not. ok) return
         requests = [requests, extra]
      end if
      if (present(delta_atol)) then
         call sensitivity_requests(self, quotes, s, QTY_DELTA, delta_atol, 'delta_atol', extra, ok, msg)
         if (.not. ok) return
         requests = [requests, extra]
      end if
      if (present(gamma_atol)) then
         call sensitivity_requests(self, quotes, s, QTY_GAMMA, gamma_atol, 'gamma_atol', extra, ok, msg)
         if (.not. ok) return
         requests = [requests, extra]
      end if
      allocate (additional(0))
      do i = 1, size(requests)
         if (.not. covered_by(requests(i), self%quotes)) additional = [additional, requests(i)]
      end do
      refined = self
      if (size(additional) == 0) return
      call build(refined, [self%quotes, additional], .true., ok, msg)
   end subroutine grid_refined_for

end module svm_prepared_fourier
