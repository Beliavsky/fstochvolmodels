!> Controlled Fourier quadrature for European vanilla slices and chains: embedded
!> Gauss-Kronrod (G7, K15) panels on [0, U] with per-quote error budgets in discounted
!> premium units, panel bisection for resolution and dyadic frequency shells for an
!> empirical tail check. The accepted grid is frozen in a fourier_plan_t that can value
!> new transform samples (for calibration) without further adaptivity.
!>
!> Translates stochvolmodels/utils/_fourier_quadrature.py (the "fourier={}" settings of
!> the Python pricers). Model samples are requested in batches through
!> chain_transform_t%log_mgfs, one row per expiry (scenario-major for several parameter
!> scenarios) and one column per contour point phi = real_phi + i u.
!>
!> QUADPACK DQK15: R. Piessens et al. (1983), QUADPACK, Springer; netlib.org/quadpack/dqk15.f
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_fourier_quadrature
   use svm_kinds, only: dp, pi, iu, is_finite
   use svm_utils, only: vec_t, cvec_t, searchsorted_left
   use svm_mgf_pricer, only: vanilla_slice_with_weights
   implicit none
   private

   integer, parameter, public :: GK_N = 15
   real(dp), parameter :: pos_nodes(8) = [0.0_dp, 0.20778495500789847_dp, 0.40584515137739717_dp, &
      0.58608723546769113_dp, 0.74153118559939444_dp, 0.86486442335976907_dp, 0.94910791234275852_dp, &
      0.99145537112081264_dp]
   real(dp), parameter :: kronrod(8) = [0.20948214108472783_dp, 0.20443294007529889_dp, 0.19035057806478541_dp, &
      0.16900472663926790_dp, 0.14065325971552592_dp, 0.10479001032225018_dp, 0.06309209262997855_dp, &
      0.02293532201052922_dp]
   real(dp), parameter :: gauss(8) = [0.41795918367346939_dp, 0.0_dp, 0.38183005050511894_dp, 0.0_dp, &
      0.27970539148927667_dp, 0.0_dp, 0.12948496616886969_dp, 0.0_dp]
   real(dp), parameter, public :: gk_nodes(GK_N) = [-pos_nodes(8:2:-1), pos_nodes]
   real(dp), parameter, public :: gk_fine(GK_N) = [kronrod(8:2:-1), kronrod]
   real(dp), parameter, public :: gk_embedded(GK_N) = [gauss(8:2:-1), gauss]

   !> output quantity of a quote row: discounted premium, its derivative in a model state
   !> variable, or the forward delta and gamma of the premium
   integer, parameter, public :: QTY_PRICE = 0, QTY_STATE = 1, QTY_DELTA = 2, QTY_GAMMA = 3

   !> tolerances and work limits (Python keyword names); per-quote tolerances and time
   !> values, when allocated, hold one strike-aligned vector per expiry
   type, public :: fourier_settings_t
      real(dp) :: price_atol = 1.0e-6_dp
      real(dp) :: price_rtol = 0.0_dp
      real(dp) :: initial_cutoff = -1.0_dp   !< negative: 0.5 for chains, 1 for slices (Python defaults)
      real(dp) :: max_cutoff = 16384.0_dp
      integer :: max_nodes = 32767
      integer :: max_refinements = 512
      type(vec_t), allocatable :: price_atol_quotes(:)
      type(vec_t), allocatable :: time_values(:)
   end type fourier_settings_t

   !> frozen consecutive panels on [0, U] with flattened nodes and aligned du weights
   type, public :: fourier_plan_t
      real(dp), allocatable :: edges(:), nodes(:), weights(:), embedded_weights(:)
   contains
      procedure :: price_vanillas => plan_price_vanillas
      procedure :: vanilla_sensitivities => plan_vanilla_sensitivities
      procedure :: n_nodes => plan_n_nodes
   end type fourier_plan_t

   !> work performed and errors at the quote with the largest error relative to its budget
   type, public :: quadrature_diagnostics_t
      real(dp) :: maturity = 0.0_dp, strike = 0.0_dp, cutoff = 0.0_dp
      integer :: panels = 0, evaluations = 0, refinements = 0
      real(dp) :: resolution_error = huge(1.0_dp), tail_estimate = huge(1.0_dp)
   end type quadrature_diagnostics_t

   !> batched log transforms: values(n_rows, size(phi)); ok = .false. with msg on failure
   type, abstract, public :: chain_transform_t
   contains
      procedure(log_mgfs_iface), deferred :: log_mgfs
   end type chain_transform_t

   abstract interface
      subroutine log_mgfs_iface(self, phi, values, ok, msg)
         import :: chain_transform_t, dp
         class(chain_transform_t), intent(inout) :: self
         complex(dp), intent(in) :: phi(:)
         complex(dp), allocatable, intent(out) :: values(:, :)
         logical, intent(out) :: ok
         character(len=:), allocatable, intent(out) :: msg
      end subroutine log_mgfs_iface
   end interface

   type :: panel_t
      real(dp) :: right = 0.0_dp
      integer :: shell = 0
      complex(dp), allocatable :: samples(:, :)   ! (n_rows, GK_N)
      real(dp), allocatable :: error(:), mass(:)   ! per quote
   end type panel_t

   public :: make_plan, integrate_vanilla_chain, integrate_vanilla_slice, premium_budget, half_contour_scale
   public :: diagnostics_to_str

contains

   pure integer function plan_n_nodes(self)
      class(fourier_plan_t), intent(in) :: self
      plan_n_nodes = size(self%nodes)
   end function plan_n_nodes

   !> nodes and weights of consecutive panels with the given edges (_map_panels)
   subroutine map_panels(edges, nodes, fine, coarse, ok)
      real(dp), intent(in) :: edges(:)
      real(dp), intent(out) :: nodes(:, :), fine(:, :), coarse(:, :)   ! (GK_N, n_panels)
      logical, intent(out) :: ok
      integer :: i
      real(dp) :: hw, mid
      ok = .true.
      do i = 1, size(edges) - 1
         hw = 0.5_dp*(edges(i + 1) - edges(i))
         mid = edges(i) + hw
         nodes(:, i) = mid + hw*gk_nodes
         fine(:, i) = hw*gk_fine
         coarse(:, i) = hw*gk_embedded
         if (nodes(1, i) <= edges(i) .or. nodes(GK_N, i) >= edges(i + 1) .or. &
             any(nodes(2:, i) - nodes(:GK_N - 1, i) <= 0.0_dp)) ok = .false.
      end do
   end subroutine map_panels

   !> build a plan from panel edges 0 = e_0 < e_1 < ... < e_n = U
   function make_plan(edges) result(plan)
      real(dp), intent(in) :: edges(:)
      type(fourier_plan_t) :: plan
      real(dp), allocatable :: nodes(:, :), fine(:, :), coarse(:, :)
      integer :: np_
      logical :: ok
      np_ = size(edges) - 1
      if (np_ < 1 .or. edges(1) /= 0.0_dp) error stop 'panel edges must increase strictly from zero'
      if (any(edges(2:) - edges(:np_) <= 0.0_dp)) error stop 'panel edges must increase strictly from zero'
      allocate (nodes(GK_N, np_), fine(GK_N, np_), coarse(GK_N, np_))
      call map_panels(edges, nodes, fine, coarse, ok)
      if (.not. ok) error stop 'panel nodes cannot be resolved in floating point'
      plan%edges = edges
      plan%nodes = reshape(nodes, [GK_N*np_])
      plan%weights = reshape(fine, [GK_N*np_])
      plan%embedded_weights = reshape(coarse, [GK_N*np_])
   end function make_plan

   !> value vanillas from new samples on the frozen nodes (FourierPlan.price_vanillas)
   function plan_price_vanillas(self, log_mgf, forward, strikes, optiontypes, discfactor, is_spot_measure) &
      result(prices)
      class(fourier_plan_t), intent(in) :: self
      complex(dp), intent(in) :: log_mgf(:)
      real(dp), intent(in) :: forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      logical, intent(in), optional :: is_spot_measure
      real(dp) :: prices(size(strikes))
      real(dp) :: df, rp
      logical :: spot
      df = 1.0_dp; spot = .true.
      if (present(discfactor)) df = discfactor
      if (present(is_spot_measure)) spot = is_spot_measure
      rp = merge(-0.5_dp, 0.5_dp, spot)
      prices = vanilla_slice_with_weights(log_mgf, rp + iu*self%nodes, self%weights, forward, strikes, optiontypes, &
                                          df, spot, legacy_sum=.false.)
   end function plan_price_vanillas

   !> invert derivative numerators (n_nodes, n_columns) of the half-contour integral to
   !> premium sensitivities (n_strikes, n_columns); quantities(c) gives the units of column c
   !> (default QTY_STATE). The additive call term of the forward delta is not included.
   function plan_vanilla_sensitivities(self, derivatives, forward, strikes, discfactor, quantities) result(values)
      class(fourier_plan_t), intent(in) :: self
      complex(dp), intent(in) :: derivatives(:, :)
      real(dp), intent(in) :: forward, strikes(:), discfactor
      integer, intent(in), optional :: quantities(:)
      real(dp) :: values(size(strikes), size(derivatives, 2))
      complex(dp) :: weighted(size(derivatives, 1), size(derivatives, 2)), phase(size(derivatives, 1))
      integer :: k, c, qty(size(derivatives, 2))
      qty = QTY_STATE
      if (present(quantities)) qty = quantities
      do c = 1, size(derivatives, 2)
         weighted(:, c) = derivatives(:, c)*(self%weights/(self%nodes**2 + 0.25_dp))
      end do
      do k = 1, size(strikes)
         phase = exp(-iu*(log(forward) - log(strikes(k)))*self%nodes)
         do c = 1, size(derivatives, 2)
            values(k, c) = -half_contour_scale(forward, strikes(k), discfactor, qty(c)) &
                           *real(sum(phase*weighted(:, c)), dp)
         end do
      end do
   end function plan_vanilla_sensitivities

   !> discounted sqrt(F K)/pi scale of the half-contour integral, including the inverse
   !> forward powers of the forward delta (1/F) and gamma (1/F^2) numerators
   pure elemental real(dp) function half_contour_scale(forward, strike, discount, quantity)
      real(dp), intent(in) :: forward, strike, discount
      integer, intent(in), optional :: quantity
      integer :: q
      q = QTY_PRICE
      if (present(quantity)) q = quantity
      select case (q)
      case (QTY_DELTA)
         half_contour_scale = discount*(sqrt(strike)/sqrt(forward))/pi
      case (QTY_GAMMA)
         half_contour_scale = discount*(sqrt(strike)/sqrt(forward))/pi/forward
      case default
         half_contour_scale = discount*sqrt(forward)*sqrt(strike)/pi
      end select
   end function half_contour_scale

   !> half of each quote's discounted premium tolerance atol + rtol * time value
   function premium_budget(n, price_atol, price_rtol, atol_quotes, time_values) result(budget)
      integer, intent(in) :: n
      real(dp), intent(in) :: price_atol, price_rtol
      real(dp), intent(in), optional :: atol_quotes(:), time_values(:)
      real(dp) :: budget(n)
      if (present(atol_quotes)) then
         budget = atol_quotes
      else
         budget = price_atol
      end if
      if (any(budget <= 0.0_dp) .or. .not. all(is_finite(budget))) &
         error stop 'absolute premium tolerances must be positive and finite'
      if (price_rtol < 0.0_dp) error stop 'relative tolerance must be finite and nonnegative'
      if (price_rtol > 0.0_dp) then
         if (.not. present(time_values)) error stop 'relative tolerance needs a time value per strike'
         budget = budget + price_rtol*time_values
      end if
      budget = 0.5_dp*budget
   end function premium_budget

   function diagnostics_to_str(d) result(s)
      type(quadrature_diagnostics_t), intent(in) :: d
      character(len=:), allocatable :: s
      character(len=300) :: buf
      write (buf, '(a,g12.5,a,g12.5,a,g12.5,a,i0,a,i0,a,i0,a,es10.3,a,es10.3)') 'maturity=', d%maturity, &
         ' strike=', d%strike, ' cutoff=', d%cutoff, ' panels=', d%panels, ' evaluations=', d%evaluations, &
         ' refinements=', d%refinements, ' resolution_error=', d%resolution_error, ' tail_estimate=', d%tail_estimate
      s = trim(buf)
   end function diagnostics_to_str

   !> preflight all quotes together and value every expiry on the accepted frozen grid
   !> (integrate_vanilla_chain). settings(i) applies to expiry i (size 1: all expiries).
   !> With scenario_count > 1, transform rows are scenario-major and prices holds one
   !> array per row. initial_edges/initial_refinements start a validation run from a
   !> prescribed partition. ok = .false. with msg and diagnostics on failure.
   !>
   !> Options used by prepared grids (svm_prepared_fourier): rows may repeat a maturity;
   !> quantities(r) selects a premium (the transform row is log M) or a derivative (the row is
   !> the differentiated half-contour numerator); budgets(r) replaces the tolerances of
   !> settings for row r; fixed_plan values all rows on a frozen grid and fails instead of
   !> refining; discarded_evaluations carries cumulative work of earlier preparations.
   subroutine integrate_vanilla_chain(transform, ttms, forwards, discfactors, strikes_ttms, optiontypes_ttms, &
                                      is_spot_measure, settings, plan, prices, diag, ok, msg, seed_panels, &
                                      scenario_count, initial_edges, initial_refinements, quantities, budgets, &
                                      fixed_plan, discarded_evaluations)
      class(chain_transform_t), intent(inout) :: transform
      real(dp), intent(in) :: ttms(:), forwards(:), discfactors(:)
      type(vec_t), intent(in) :: strikes_ttms(:)
      type(cvec_t), intent(in) :: optiontypes_ttms(:)
      logical, intent(in) :: is_spot_measure
      type(fourier_settings_t), intent(in) :: settings(:)
      type(fourier_plan_t), intent(out) :: plan
      type(vec_t), allocatable, intent(out) :: prices(:)
      type(quadrature_diagnostics_t), intent(out) :: diag
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      integer, intent(in), optional :: seed_panels, scenario_count
      real(dp), intent(in), optional :: initial_edges(:)
      integer, intent(in), optional :: initial_refinements
      integer, intent(in), optional :: quantities(:)
      type(vec_t), intent(in), optional :: budgets(:)
      type(fourier_plan_t), intent(in), optional :: fixed_plan
      integer, intent(in), optional :: discarded_evaluations

      type(panel_t), allocatable :: panels(:), new_panels(:)
      integer :: n_exp, nsc, n_rows, nq, r, e, q, k, seeds, evaluations, refinements, idx, i, last_shell
      integer, allocatable :: q_row(:), shells(:), row_qty(:)
      real(dp), allocatable :: q_strike(:), q_lm(:), q_scale(:), budget(:), resolution(:), tail(:), ratio(:)
      real(dp), allocatable :: ends(:), shell_ends(:), edges(:), row_fwd(:), row_df(:), row_ttm(:)
      real(dp) :: real_phi, initial_cutoff, max_cutoff, left, right, mid
      logical :: fixed
      integer :: max_nodes, max_refinements
      logical :: tail_known
      complex(dp), allocatable :: row_samples(:)
      type(fourier_settings_t) :: st

      ok = .true.
      msg = ''
      n_exp = size(ttms)
      nsc = 1
      if (present(scenario_count)) nsc = scenario_count
      seeds = 9
      if (present(seed_panels)) seeds = seed_panels
      n_rows = n_exp*nsc
      if (size(forwards) /= n_exp .or. size(discfactors) /= n_exp .or. size(strikes_ttms) /= n_exp .or. &
          size(optiontypes_ttms) /= n_exp) error stop 'integrate_vanilla_chain: one quote row per expiry'
      if (size(settings) /= 1 .and. size(settings) /= n_exp) error stop 'integrate_vanilla_chain: settings size'
      initial_cutoff = settings(1)%initial_cutoff
      if (initial_cutoff < 0.0_dp) initial_cutoff = 0.5_dp
      max_cutoff = settings(1)%max_cutoff
      max_nodes = settings(1)%max_nodes
      max_refinements = settings(1)%max_refinements
      if (initial_cutoff <= 0.0_dp .or. max_cutoff < initial_cutoff) error stop 'require ordered positive cutoffs'
      real_phi = merge(-0.5_dp, 0.5_dp, is_spot_measure)

      ! quotes of all rows, scenario-major
      fixed = present(fixed_plan)
      allocate (row_fwd(n_rows), row_df(n_rows), row_ttm(n_rows), row_qty(n_rows))
      nq = 0
      do r = 1, n_rows
         e = mod(r - 1, n_exp) + 1
         row_fwd(r) = forwards(e); row_df(r) = discfactors(e); row_ttm(r) = ttms(e)
         row_qty(r) = QTY_PRICE
         if (present(quantities)) row_qty(r) = quantities(e)
         nq = nq + size(strikes_ttms(e)%v)
      end do
      if (present(budgets)) then
         if (size(budgets) /= n_exp) error stop 'integrate_vanilla_chain: one budget vector per row'
      end if
      allocate (q_row(nq), q_strike(nq), q_lm(nq), q_scale(nq), budget(nq))
      q = 0
      do r = 1, n_rows
         e = mod(r - 1, n_exp) + 1
         st = settings(min(e, size(settings)))
         k = size(strikes_ttms(e)%v)
         q_row(q + 1:q + k) = r
         q_strike(q + 1:q + k) = strikes_ttms(e)%v
         if (present(budgets)) then
            budget(q + 1:q + k) = budgets(e)%v
         else if (allocated(st%price_atol_quotes)) then
            if (allocated(st%time_values)) then
               budget(q + 1:q + k) = premium_budget(k, st%price_atol, st%price_rtol, st%price_atol_quotes(e)%v, &
                                                    st%time_values(e)%v)
            else
               budget(q + 1:q + k) = premium_budget(k, st%price_atol, st%price_rtol, st%price_atol_quotes(e)%v)
            end if
         else if (allocated(st%time_values)) then
            budget(q + 1:q + k) = premium_budget(k, st%price_atol, st%price_rtol, time_values=st%time_values(e)%v)
         else
            budget(q + 1:q + k) = premium_budget(k, st%price_atol, st%price_rtol)
         end if
         q = q + k
      end do
      q_lm = log(row_fwd(q_row)) - log(q_strike)
      q_scale = half_contour_scale(row_fwd(q_row), q_strike, row_df(q_row), row_qty(q_row))
      allocate (resolution(nq), tail(nq))
      resolution = huge(1.0_dp); tail = huge(1.0_dp)
      tail_known = .false.
      evaluations = 0
      if (present(discarded_evaluations)) evaluations = discarded_evaluations
      refinements = 0
      if (present(initial_refinements)) refinements = initial_refinements
      allocate (panels(0))

      ! starting partition
      if (fixed) then
         edges = fixed_plan%edges
      else if (present(initial_edges)) then
         edges = initial_edges
      end if
      if (allocated(edges)) then
         if (edges(size(edges)) > max_cutoff) then
            call fail('validation cutoff budget exhausted'); return
         end if
         if (refinements > max_refinements) then
            call fail('validation refinement budget exhausted'); return
         end if
         shell_ends = [initial_cutoff]
         do while (shell_ends(size(shell_ends)) < edges(size(edges)))
            shell_ends = [shell_ends, 2.0_dp*shell_ends(size(shell_ends))]
         end do
         allocate (shells(size(edges) - 1))
         do i = 1, size(shells)
            shells(i) = searchsorted_left(shell_ends, edges(i + 1)) - 1
         end do
         call sample(edges, shells, panels)
         deallocate (edges)
         if (.not. ok) return
      else
         ends = [initial_cutoff]
         do while (size(ends) < min(seeds, max_nodes/GK_N) .and. ends(size(ends)) <= max_cutoff/2.0_dp)
            ends = [ends, 2.0_dp*ends(size(ends))]
         end do
         shells = [(i, i=0, size(ends) - 1)]
         call sample([0.0_dp, ends], shells, panels)
         if (.not. ok) return
      end if

      do
         resolution = 0.0_dp
         do i = 1, size(panels)
            resolution = resolution + panels(i)%error
         end do
         last_shell = panels(size(panels))%shell
         if (last_shell >= 2) then
            tail = max(shell_mass(last_shell - 1), shell_mass(last_shell))
            tail_known = .true.
         end if
         if (any(resolution > budget)) then
            if (fixed) then
               call fail('prepared grid requires panel refinement'); return
            end if
            if (refinements >= max_refinements) then
               call fail('panel refinement budget exhausted'); return
            end if
            allocate (ratio(size(panels)))
            do i = 1, size(panels)
               ratio(i) = maxval(panels(i)%error/budget)
            end do
            idx = maxloc(ratio, dim=1)
            deallocate (ratio)
            left = 0.0_dp
            if (idx > 1) left = panels(idx - 1)%right
            right = panels(idx)%right
            mid = left + (right - left)/2.0_dp
            call sample([left, mid, right], [panels(idx)%shell, panels(idx)%shell], new_panels)
            if (.not. ok) return
            panels = [panels(1:idx - 1), new_panels, panels(idx + 1:)]
            refinements = refinements + 1
         else if (any(tail > budget)) then
            if (fixed) then
               call fail('prepared grid requires a wider cutoff'); return
            end if
            right = panels(size(panels))%right
            if (right > max_cutoff/2.0_dp) then
               call fail('cutoff budget exhausted'); return
            end if
            call sample([right, 2.0_dp*right], [last_shell + 1], new_panels)
            if (.not. ok) return
            panels = [panels, new_panels]
         else
            exit
         end if
      end do

      if (fixed) then
         plan = fixed_plan
      else
         allocate (edges(size(panels) + 1))
         edges(1) = 0.0_dp
         do i = 1, size(panels)
            edges(i + 1) = panels(i)%right
         end do
         plan = make_plan(edges)
      end if
      allocate (prices(n_rows))
      do r = 1, n_rows
         e = mod(r - 1, n_exp) + 1
         row_samples = [(panels(i)%samples(r, :), i=1, size(panels))]
         if (row_qty(r) == QTY_PRICE) then
            prices(r)%v = plan%price_vanillas(row_samples, row_fwd(r), strikes_ttms(e)%v, optiontypes_ttms(e)%v, &
                                              row_df(r), is_spot_measure)
         else
            call row_sensitivities(prices(r)%v)
            ! derivative of the additive D*F call term
            if (row_qty(r) == QTY_DELTA) then
               where (optiontypes_ttms(e)%v == 'C' .or. optiontypes_ttms(e)%v == 'IC') &
                  prices(r)%v = prices(r)%v + row_df(r)
            end if
         end if
         if (.not. all(is_finite(prices(r)%v))) then
            if (row_qty(r) == QTY_PRICE) then
               call fail('nonfinite vanilla premium')
            else
               call fail('nonfinite vanilla sensitivity')
            end if
            return
         end if
      end do
      call make_diagnostics()

   contains

      subroutine row_sensitivities(out)
         real(dp), allocatable, intent(out) :: out(:)
         real(dp), allocatable :: sens(:, :)
         sens = plan%vanilla_sensitivities(reshape(row_samples, [size(row_samples), 1]), row_fwd(r), &
                                           strikes_ttms(e)%v, row_df(r), [row_qty(r)])
         out = sens(:, 1)
      end subroutine row_sensitivities

      function shell_mass(shell) result(m)
         integer, intent(in) :: shell
         real(dp) :: m(nq)
         integer :: j
         m = 0.0_dp
         do j = 1, size(panels)
            if (panels(j)%shell == shell) m = m + panels(j)%mass
         end do
      end function shell_mass

      subroutine make_diagnostics()
         real(dp) :: score(nq)
         integer :: worst
         if (tail_known) then
            score = max(resolution, tail)
         else
            score = resolution
         end if
         worst = maxloc(score/budget, dim=1)
         diag%maturity = row_ttm(q_row(worst))
         diag%strike = q_strike(worst)
         diag%cutoff = 0.0_dp
         if (size(panels) > 0) diag%cutoff = panels(size(panels))%right
         diag%panels = size(panels)
         diag%evaluations = evaluations
         diag%refinements = refinements
         diag%resolution_error = resolution(worst)
         diag%tail_estimate = tail(worst)
      end subroutine make_diagnostics

      subroutine fail(reason)
         character(len=*), intent(in) :: reason
         ok = .false.
         call make_diagnostics()
         msg = reason//'. '//diagnostics_to_str(diag)
      end subroutine fail

      !> evaluate the chain transforms and embedded estimates on the requested panels
      subroutine sample(pedges, pshells, out)
         real(dp), intent(in) :: pedges(:)
         integer, intent(in) :: pshells(:)
         type(panel_t), allocatable, intent(out) :: out(:)
         real(dp), allocatable :: nodes(:, :), fine(:, :), coarse(:, :), u(:), denom(:)
         complex(dp), allocatable :: phi(:), values(:, :), kernels(:, :), phase(:)
         character(len=:), allocatable :: tmsg
         logical :: okm, okt
         integer :: np_, pidx, c0, qq
         np_ = size(pedges) - 1
         if (evaluations + np_*GK_N > max_nodes) then
            call fail('frequency evaluation budget exhausted'); return
         end if
         allocate (nodes(GK_N, np_), fine(GK_N, np_), coarse(GK_N, np_))
         if (fixed) then
            nodes = reshape(fixed_plan%nodes, [GK_N, np_])
            fine = reshape(fixed_plan%weights, [GK_N, np_])
            coarse = reshape(fixed_plan%embedded_weights, [GK_N, np_])
         else
            call map_panels(pedges, nodes, fine, coarse, okm)
            if (.not. okm) then
               call fail('panel nodes cannot be resolved in floating point'); return
            end if
         end if
         u = reshape(nodes, [GK_N*np_])
         phi = real_phi + iu*u
         evaluations = evaluations + size(phi)
         call transform%log_mgfs(phi, values, okt, tmsg)
         if (.not. okt) then
            call fail(tmsg); return
         end if
         if (size(values, 1) /= n_rows .or. size(values, 2) /= size(phi)) &
            error stop 'log transform needs one value per expiry and contour point'
         if (.not. all(is_finite(real(values))) .or. .not. all(is_finite(aimag(values)))) then
            if (all(row_qty == QTY_PRICE)) then
               call fail('nonfinite log transform')
            else
               call fail('nonfinite log transform or differentiated numerator')
            end if
            return
         end if
         denom = u**2 + 0.25_dp
         allocate (kernels(n_rows, size(phi)))
         do r = 1, n_rows
            if (row_qty(r) == QTY_PRICE) then
               kernels(r, :) = exp(values(r, :))/denom
            else
               kernels(r, :) = values(r, :)/denom
            end if
         end do
         if (.not. all(is_finite(real(kernels))) .or. .not. all(is_finite(aimag(kernels)))) then
            call fail('nonfinite premium integral'); return
         end if
         allocate (out(np_))
         do pidx = 1, np_
            c0 = (pidx - 1)*GK_N
            out(pidx)%right = pedges(pidx + 1)
            out(pidx)%shell = pshells(pidx)
            out(pidx)%samples = values(:, c0 + 1:c0 + GK_N)
            allocate (out(pidx)%error(nq), out(pidx)%mass(nq))
            do qq = 1, nq
               phase = exp(-iu*q_lm(qq)*nodes(:, pidx))
               out(pidx)%error(qq) = q_scale(qq)*abs(sum(real(phase*kernels(q_row(qq), c0 + 1:c0 + GK_N), dp) &
                                                         *(fine(:, pidx) - coarse(:, pidx))))
               out(pidx)%mass(qq) = q_scale(qq)*sum(abs(kernels(q_row(qq), c0 + 1:c0 + GK_N))*fine(:, pidx))
            end do
            if (.not. all(is_finite(out(pidx)%error)) .or. .not. all(is_finite(out(pidx)%mass))) then
               call fail('nonfinite premium integral'); return
            end if
         end do
      end subroutine sample

   end subroutine integrate_vanilla_chain

   !> one slice priced from its own transform callback (integrate_vanilla_slice): one seed
   !> panel; Python's slice default initial cutoff is 1 (set settings%initial_cutoff = 1)
   subroutine integrate_vanilla_slice(transform, maturity, forward, strikes, optiontypes, discfactor, &
                                      is_spot_measure, settings, plan, prices, diag, ok, msg)
      class(chain_transform_t), intent(inout) :: transform
      real(dp), intent(in) :: maturity, forward, strikes(:), discfactor
      character(len=*), intent(in) :: optiontypes(:)
      logical, intent(in) :: is_spot_measure
      type(fourier_settings_t), intent(in) :: settings
      type(fourier_plan_t), intent(out) :: plan
      real(dp), allocatable, intent(out) :: prices(:)
      type(quadrature_diagnostics_t), intent(out) :: diag
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      type(vec_t) :: k(1)
      type(cvec_t) :: t(1)
      type(vec_t), allocatable :: p(:)
      type(fourier_settings_t) :: st
      st = settings
      if (st%initial_cutoff < 0.0_dp) st%initial_cutoff = 1.0_dp
      k(1)%v = strikes
      allocate (t(1)%v(size(optiontypes)))
      t(1)%v = optiontypes
      call integrate_vanilla_chain(transform, [maturity], [forward], [discfactor], k, t, is_spot_measure, [st], &
                                   plan, p, diag, ok, msg, seed_panels=1)
      if (ok) prices = p(1)%v
   end subroutine integrate_vanilla_slice

end module svm_fourier_quadrature
