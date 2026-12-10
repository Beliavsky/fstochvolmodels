!> Fixed-grid analytic calibration with independent premium validation.
!>
!> A preflight integrates the chain for a few stressed parameter vectors (lower vol
!> levels, stronger leverage and vol-of-vol) and freezes the accepted Gauss-Kronrod grid.
!> The optimizer then values every trial on that grid. The fitted premiums are checked
!> against an independent, bisected and extended grid; a miss triggers one restart from
!> the fit on the finer grid.
!>
!> Translates stochvolmodels/pricers/_fourier_calibration.py. A model supplies its
!> transform (and optionally the transform Jacobian) and inequality constraints through
!> fourier_model_t.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_fourier_calibration
   use svm_kinds, only: dp, iu, is_finite
   use svm_utils, only: vec_t, cvec_t, flatten
   use svm_bsm, only: bsm_vega
   use svm_option_chain, only: option_chain_t, new_option_chain
   use svm_fourier_quadrature, only: chain_transform_t, fourier_settings_t, fourier_plan_t, &
                                     quadrature_diagnostics_t, integrate_vanilla_chain, premium_budget, &
                                     diagnostics_to_str
   use svm_optimize, only: objective_t, minimize_slsqp
   implicit none
   private

   !> model interface: transform values(n_ttm, n_phi) of log E[exp(-phi X_T)] for a vector
   type, abstract, public :: fourier_model_t
      integer :: n_constraints = 0
      logical :: has_jacobian = .false.
   contains
      procedure(transform_iface), deferred :: transform
      procedure :: jacobian => default_jacobian
      procedure :: constraints => default_constraints
   end type fourier_model_t

   abstract interface
      subroutine transform_iface(self, vector, ttms, phi, values, ok, msg)
         import :: fourier_model_t, dp
         class(fourier_model_t), intent(inout) :: self
         real(dp), intent(in) :: vector(:), ttms(:)
         complex(dp), intent(in) :: phi(:)
         complex(dp), allocatable, intent(out) :: values(:, :)
         logical, intent(out) :: ok
         character(len=:), allocatable, intent(out) :: msg
      end subroutine transform_iface
   end interface

   !> rows of several parameter vectors (scenario-major) for the chain integrator
   type, extends(chain_transform_t) :: scenario_transform_t
      class(fourier_model_t), pointer :: model => null()
      real(dp), allocatable :: vectors(:, :)   ! (n_params, n_scenarios)
      real(dp), allocatable :: ttms(:)
   contains
      procedure :: log_mgfs => scenario_log_mgfs
   end type scenario_transform_t

   type, public :: fourier_calibration_t
      type(option_chain_t) :: chain                    !< active quotes only
      real(dp), allocatable :: market(:), weights(:), tolerance(:)
      type(fourier_settings_t), allocatable :: settings(:)
      class(fourier_model_t), pointer :: model => null()
   contains
      procedure :: init => cal_init
      procedure :: plan => cal_plan
      procedure :: fixed_prices => cal_fixed_prices
      procedure :: loss => cal_loss
      procedure :: fit => cal_fit
   end type fourier_calibration_t

   !> SLSQP objective on a frozen plan; failed trials are penalized with 1e12
   type, extends(objective_t) :: fixed_grid_objective_t
      type(fourier_calibration_t), pointer :: cal => null()
      type(fourier_plan_t) :: plan
      logical :: penalize_trials = .true.
      integer :: invalid = 0
      character(len=:), allocatable :: first_error, last_error
   contains
      procedure :: f => fg_objective_f
      procedure :: fg => fg_objective_fg
      procedure :: c => fg_objective_c
   end type fixed_grid_objective_t

   public :: stress_vectors

contains

   subroutine default_jacobian(self, vector, ttms, phi, logs, ders, ok, msg)
      class(fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:), ttms(:)
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: logs(:, :), ders(:, :, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      allocate (logs(size(ttms), size(phi)), ders(size(ttms), size(phi), size(vector)))
      ok = .false.
      msg = 'model has no transform Jacobian'
      if (self%has_jacobian) error stop 'fourier_model_t: has_jacobian requires a jacobian override'
   end subroutine default_jacobian

   function default_constraints(self, vector) result(c)
      class(fourier_model_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:)
      real(dp), allocatable :: c(:)
      allocate (c(self%n_constraints))
      c = 0.0_dp
   end function default_constraints

   subroutine scenario_log_mgfs(self, phi, values, ok, msg)
      class(scenario_transform_t), intent(inout) :: self
      complex(dp), intent(in) :: phi(:)
      complex(dp), allocatable, intent(out) :: values(:, :)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      complex(dp), allocatable :: v(:, :)
      integer :: s, nt
      nt = size(self%ttms)
      allocate (values(nt*size(self%vectors, 2), size(phi)))
      do s = 1, size(self%vectors, 2)
         call self%model%transform(self%vectors(:, s), self%ttms, phi, v, ok, msg)
         if (.not. ok) then
            msg = 'transform failed at a preflight parameter vector: '//msg
            return
         end if
         values((s - 1)*nt + 1:s*nt, :) = v
      end do
   end subroutine scenario_log_mgfs

   logical function feasible(model, vector)
      class(fourier_model_t), intent(inout) :: model
      real(dp), intent(in) :: vector(:)
      real(dp), allocatable :: c(:)
      c = model%constraints(vector)
      feasible = all(c >= -1e-8_dp)
   end function feasible

   !> lower initial/long-run levels and stronger leverage/vol-of-vol within the bounds;
   !> leverage and vol-of-vol are the last two coordinates (_stress_vectors)
   function stress_vectors(model, start, lb, ub, level_indices, ok) result(samples)
      class(fourier_model_t), intent(inout) :: model
      real(dp), intent(in) :: start(:), lb(:), ub(:)
      integer, intent(in) :: level_indices(:)
      logical, intent(out) :: ok
      real(dp), allocatable :: samples(:, :)
      real(dp) :: base(size(start)), origin(size(start)), levels(size(start)), skew(size(start))
      real(dp) :: target(size(start)), trial(size(start)), cand(size(start), 7), endpoint
      real(dp), parameter :: step(5) = [1.0_dp, 0.5_dp, 0.25_dp, 0.125_dp, 0.0625_dp]
      integer :: n, it, c, s
      logical :: dup
      ok = .true.
      n = size(start)
      base = min(max(start, lb), ub)
      samples = reshape(base, [n, 1])
      origin = base
      if (.not. feasible(model, origin)) then
         origin(n - 1:n) = [min(max(0.0_dp, lb(n - 1)), ub(n - 1)), lb(n)]
         if (.not. feasible(model, origin)) origin(:n - 2) = ub(:n - 2)
         if (.not. feasible(model, origin)) then
            ok = .false.
            return
         end if
      end if
      levels = base
      if (size(level_indices) > 0) levels(level_indices) = levels(level_indices) + &
                                                           0.25_dp*(lb(level_indices) - levels(level_indices))
      skew = base
      endpoint = merge(lb(n - 1), ub(n - 1), base(n - 1) <= 0.0_dp)
      skew(n - 1) = skew(n - 1) + 0.15_dp*(endpoint - skew(n - 1))
      skew(n) = skew(n) + 0.15_dp*(ub(n) - skew(n))
      do it = 1, 2
         if (it == 1) then
            target = levels
         else
            target = skew
         end if
         do c = 1, 5
            cand(:, c) = origin + (target - origin)*step(c)
         end do
         cand(:, 6) = target
         cand(n, 6) = lb(n)
         cand(:, 7) = origin
         do c = 1, 7
            trial = min(max(cand(:, c), lb), ub)
            if (feasible(model, trial)) then
               dup = .false.
               do s = 1, size(samples, 2)
                  if (all(samples(:, s) == trial)) dup = .true.
               end do
               if (.not. dup) samples = reshape([samples, trial], [n, size(samples, 2) + 1])
               exit
            end if
         end do
      end do
   end function stress_vectors

   !> keep active quotes (finite market vol and finite nonzero weight)
   subroutine cal_init(self, chain, market, weights, settings, model)
      class(fourier_calibration_t), intent(inout) :: self
      type(option_chain_t), intent(in) :: chain
      real(dp), intent(in) :: market(:), weights(:)
      type(fourier_settings_t), intent(in) :: settings
      class(fourier_model_t), intent(in), target :: model
      logical, allocatable :: active(:), mask(:)
      type(vec_t), allocatable :: k(:), atolq(:), tv(:)
      type(cvec_t), allocatable :: t(:)
      integer, allocatable :: keep(:)
      integer :: i, q, m, nk
      self%model => model
      active = is_finite(market) .and. is_finite(weights) .and. weights /= 0.0_dp
      if (.not. any(active)) error stop 'calibration has no finite nonzero-weight market quotes'
      self%market = pack(market, active)
      self%weights = pack(weights, active)
      allocate (keep(0), k(0), t(0), atolq(0), tv(0))
      q = 0
      do i = 1, chain%n_slices()
         m = size(chain%strikes_ttms(i)%v)
         mask = active(q + 1:q + m)
         if (any(mask)) then
            keep = [keep, i]
            k = [k, vec_t(pack(chain%strikes_ttms(i)%v, mask))]
            t = [t, cvec_t(pack(chain%optiontypes_ttms(i)%v, mask))]
            if (allocated(settings%price_atol_quotes)) &
               atolq = [atolq, vec_t(pack(settings%price_atol_quotes(i)%v, mask))]
            if (allocated(settings%time_values)) tv = [tv, vec_t(pack(settings%time_values(i)%v, mask))]
         end if
         q = q + m
      end do
      self%chain = new_option_chain(chain%ttms(keep), chain%forwards(keep), k, t, discfactors=chain%discfactors(keep))
      nk = size(keep)
      allocate (self%settings(1))
      self%settings(1) = settings
      if (allocated(settings%price_atol_quotes)) self%settings(1)%price_atol_quotes = atolq
      if (allocated(settings%time_values)) self%settings(1)%time_values = tv
      allocate (self%tolerance(0))
      do i = 1, nk
         m = size(k(i)%v)
         if (allocated(self%settings(1)%price_atol_quotes)) then
            if (allocated(self%settings(1)%time_values)) then
               self%tolerance = [self%tolerance, 2.0_dp*premium_budget(m, settings%price_atol, settings%price_rtol, &
                                 atolq(i)%v, tv(i)%v)]
            else
               self%tolerance = [self%tolerance, 2.0_dp*premium_budget(m, settings%price_atol, settings%price_rtol, &
                                 atolq(i)%v)]
            end if
         else if (allocated(self%settings(1)%time_values)) then
            self%tolerance = [self%tolerance, 2.0_dp*premium_budget(m, settings%price_atol, settings%price_rtol, &
                              time_values=tv(i)%v)]
         else
            self%tolerance = [self%tolerance, 2.0_dp*premium_budget(m, settings%price_atol, settings%price_rtol)]
         end if
      end do
   end subroutine cal_init

   !> integrate the chain for the given vectors, optionally from prescribed edges
   subroutine cal_plan(self, vectors, plan, prices, diag, ok, msg, edges, refinements)
      class(fourier_calibration_t), intent(inout) :: self
      real(dp), intent(in) :: vectors(:, :)
      type(fourier_plan_t), intent(out) :: plan
      type(vec_t), allocatable, intent(out) :: prices(:)
      type(quadrature_diagnostics_t), intent(out) :: diag
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: edges(:)
      integer, intent(in), optional :: refinements
      type(scenario_transform_t) :: tr
      tr%model => self%model
      tr%vectors = vectors
      tr%ttms = self%chain%ttms
      call integrate_vanilla_chain(tr, self%chain%ttms, self%chain%forwards, self%chain%discfactors, &
                                   self%chain%strikes_ttms, self%chain%optiontypes_ttms, .true., self%settings, &
                                   plan, prices, diag, ok, msg, scenario_count=size(vectors, 2), &
                                   initial_edges=edges, initial_refinements=refinements)
   end subroutine cal_plan

   !> premiums (and optionally the premium Jacobian (n_quotes, n_params)) on a frozen plan
   subroutine cal_fixed_prices(self, vector, plan, prices, ok, msg, price_jacobian)
      class(fourier_calibration_t), intent(inout) :: self
      real(dp), intent(in) :: vector(:)
      type(fourier_plan_t), intent(in) :: plan
      type(vec_t), allocatable, intent(out) :: prices(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), allocatable, intent(out), optional :: price_jacobian(:, :)
      complex(dp), allocatable :: logs(:, :), ders(:, :, :)
      real(dp), allocatable :: jac(:, :)
      integer :: i, q, m
      if (present(price_jacobian)) then
         call self%model%jacobian(vector, self%chain%ttms, -0.5_dp + iu*plan%nodes, logs, ders, ok, msg)
      else
         call self%model%transform(vector, self%chain%ttms, -0.5_dp + iu*plan%nodes, logs, ok, msg)
      end if
      if (.not. ok) return
      if (.not. all(is_finite(real(logs))) .or. .not. all(is_finite(aimag(logs)))) then
         ok = .false.; msg = 'nonfinite log transform on fixed grid'
         return
      end if
      allocate (prices(self%chain%n_slices()))
      if (present(price_jacobian)) allocate (price_jacobian(size(self%market), size(ders, 3)))
      q = 0
      do i = 1, self%chain%n_slices()
         prices(i)%v = plan%price_vanillas(logs(i, :), self%chain%forwards(i), self%chain%strikes_ttms(i)%v, &
                                           self%chain%optiontypes_ttms(i)%v, self%chain%discfactors(i))
         if (.not. all(is_finite(prices(i)%v))) then
            ok = .false.; msg = 'nonfinite vanilla premium'
            return
         end if
         m = size(prices(i)%v)
         if (present(price_jacobian)) then
            jac = plan%vanilla_sensitivities(ders(i, :, :), self%chain%forwards(i), self%chain%strikes_ttms(i)%v, &
                                             self%chain%discfactors(i))
            if (.not. all(is_finite(jac))) then
               ok = .false.; msg = 'nonfinite vanilla sensitivity'
               return
            end if
            price_jacobian(q + 1:q + m, :) = jac
         end if
         q = q + m
      end do
   end subroutine cal_fixed_prices

   !> weighted squared implied-vol error and, with a price Jacobian, its gradient
   subroutine cal_loss(self, prices, loss, ok, msg, price_jacobian, gradient)
      class(fourier_calibration_t), intent(inout) :: self
      type(vec_t), intent(in) :: prices(:)
      real(dp), intent(out) :: loss
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      real(dp), intent(in), optional :: price_jacobian(:, :)
      real(dp), intent(out), optional :: gradient(:)
      type(vec_t), allocatable :: ivs(:)
      real(dp), allocatable :: vols(:), resid(:), vegas(:)
      integer :: i, q, m
      ok = .true.
      msg = ''
      ivs = self%chain%compute_model_ivols_from_chain_data(prices)
      vols = flatten(ivs)
      if (.not. all(is_finite(vols))) then
         ok = .false.; msg = 'nonfinite implied volatility at an active market quote'
         return
      end if
      resid = vols - self%market
      loss = sum(self%weights*resid**2)
      if (.not. is_finite(loss)) then
         ok = .false.; msg = 'nonfinite weighted implied-volatility objective'
         return
      end if
      if (.not. present(price_jacobian)) return
      allocate (vegas(size(vols)))
      q = 0
      do i = 1, self%chain%n_slices()
         m = size(ivs(i)%v)
         vegas(q + 1:q + m) = self%chain%discfactors(i)*bsm_vega(self%chain%forwards(i), self%chain%strikes_ttms(i)%v, &
                                                               self%chain%ttms(i), ivs(i)%v)
         q = q + m
      end do
      if (.not. all(is_finite(vegas)) .or. any(vegas <= 0.0_dp)) then
         ok = .false.; msg = 'invalid discounted model Black vega at an active quote'
         return
      end if
      gradient = matmul(2.0_dp*self%weights*resid/vegas, price_jacobian)
      if (.not. all(is_finite(gradient))) then
         ok = .false.; msg = 'nonfinite calibration gradient'
      end if
   end subroutine cal_loss

   function fg_objective_f(self, x) result(fx)
      class(fixed_grid_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: fx
      type(vec_t), allocatable :: prices(:)
      logical :: ok
      character(len=:), allocatable :: msg
      call self%cal%fixed_prices(x, self%plan, prices, ok, msg)
      if (ok) call self%cal%loss(prices, fx, ok, msg)
      if (.not. ok) call penalize(self, msg, fx)
   end function fg_objective_f

   subroutine fg_objective_fg(self, x, fx, g)
      class(fixed_grid_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: fx, g(:)
      type(vec_t), allocatable :: prices(:)
      real(dp), allocatable :: jac(:, :)
      logical :: ok
      character(len=:), allocatable :: msg
      call self%cal%fixed_prices(x, self%plan, prices, ok, msg, jac)
      if (ok) call self%cal%loss(prices, fx, ok, msg, jac, g)
      if (.not. ok) then
         call penalize(self, msg, fx)
         g = 0.0_dp
      end if
   end subroutine fg_objective_fg

   subroutine penalize(self, msg, fx)
      class(fixed_grid_objective_t), intent(inout) :: self
      character(len=*), intent(in) :: msg
      real(dp), intent(out) :: fx
      if (.not. self%penalize_trials) then
         write (*, '(a)') 'Fourier calibration objective failed: '//msg
         error stop 1
      end if
      self%invalid = self%invalid + 1
      self%last_error = msg
      if (.not. allocated(self%first_error)) self%first_error = msg
      fx = 1.0e12_dp
   end subroutine penalize

   function fg_objective_c(self, x) result(cx)
      class(fixed_grid_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: cx(:)
      cx = self%cal%model%constraints(x)
   end function fg_objective_c

   !> preflight, optimize on the frozen grid, validate on a bisected and extended grid, and
   !> restart once from the fit on the finer grid if a premium misses its tolerance.
   !> ok = .false. with msg on failure (CalibrationError in Python).
   subroutine cal_fit(self, start, lb, ub, level_indices, fitted, ok, msg, use_gradient, penalize_trials, &
                      verbose, istat)
      class(fourier_calibration_t), intent(inout), target :: self
      real(dp), intent(in) :: start(:), lb(:), ub(:)
      integer, intent(in) :: level_indices(:)
      real(dp), intent(out) :: fitted(:)
      logical, intent(out) :: ok
      character(len=:), allocatable, intent(out) :: msg
      logical, intent(in), optional :: use_gradient, penalize_trials, verbose
      integer, intent(out), optional :: istat
      real(dp), allocatable :: scenarios(:, :), x(:), edges(:), mids(:), delta(:), ratio(:), jac(:, :), g(:)
      type(fourier_plan_t) :: plan, finer
      type(vec_t), allocatable :: prices(:), reference(:)
      type(quadrature_diagnostics_t) :: diag
      type(fixed_grid_objective_t), target :: obj
      logical :: grad, verb, okv
      integer :: attempt, ist, i, worst
      real(dp) :: lossv
      character(len=:), allocatable :: m2
      character(len=300) :: buf
      grad = .false.; verb = .false.
      if (present(use_gradient)) grad = use_gradient
      if (present(verbose)) verb = verbose
      if (present(istat)) istat = 0
      scenarios = stress_vectors(self%model, start, lb, ub, level_indices, ok)
      if (.not. ok) then
         msg = 'no feasible preflight stress anchor within calibration bounds'
         return
      end if
      call self%plan(scenarios, plan, prices, diag, ok, msg)
      if (.not. ok) then
         msg = 'Fourier calibration preflight failed: '//msg
         return
      end if
      if (verb) write (*, '(a,i0,a,i0,a,a)') 'accepted preflight grid with ', plan%n_nodes(), ' nodes for ', &
         size(scenarios, 2), ' scenarios: ', diagnostics_to_str(diag)
      x = start
      do attempt = 1, 2
         obj%cal => self
         obj%plan = plan
         obj%n_constraints = self%model%n_constraints
         obj%has_gradient = grad
         obj%n_evals = 0
         if (present(penalize_trials)) obj%penalize_trials = penalize_trials
         call minimize_slsqp(obj, x, lb, ub, ist, verbose=verb)
         if (present(istat)) istat = ist
         if (ist /= 0) then
            ok = .false.
            write (buf, '(a,i0)') 'Calibration failed: SLSQP exit mode ', ist
            msg = trim(buf)
            fitted = x
            return
         end if
         if (.not. feasible(self%model, x)) then
            ok = .false.; msg = 'fitted parameters violate calibration constraints'
            fitted = x
            return
         end if
         call self%fixed_prices(x, plan, prices, ok, msg)
         if (.not. ok) then
            msg = 'Fourier calibration final fixed-grid valuation failed: '//msg
            return
         end if
         ! independent validation: bisect every panel and add one shell
         edges = [plan%edges, 2.0_dp*plan%edges(size(plan%edges))]
         mids = edges(:size(edges) - 1) + 0.5_dp*(edges(2:) - edges(:size(edges) - 1))
         edges = merge_sorted(edges, mids)
         call self%plan(reshape(x, [size(x), 1]), finer, reference, diag, ok, msg, edges, size(mids))
         if (.not. ok) then
            msg = 'Fourier calibration independent premium validation failed: '//msg
            return
         end if
         delta = abs(flatten(prices) - flatten(reference))
         ratio = delta/self%tolerance
         worst = maxloc(ratio, dim=1)
         if (verb) write (*, '(a,i0,a,i0,a,i0,a,es12.4,a,es12.4)') 'fit ', attempt, ': ', plan%n_nodes(), &
            ' fixed nodes, ', finer%n_nodes(), ' validation nodes, maximum premium difference ', maxval(delta), &
            ', largest tolerance ratio ', ratio(worst)
         if (delta(worst) <= self%tolerance(worst)) then
            call self%loss(prices, lossv, okv, m2)
            if (okv) call self%loss(reference, lossv, okv, m2)
            if (okv .and. grad) then
               call self%fixed_prices(x, plan, prices, okv, m2, jac)
               allocate (g(size(x)))
               if (okv) call self%loss(prices, lossv, okv, m2, jac, g)
            end if
            if (.not. okv) then
               ok = .false.; msg = 'Fourier calibration final implied-volatility validation failed: '//m2
               return
            end if
            if (verb .and. obj%invalid > 0) write (*, '(a,i0,a,a)') 'rejected ', obj%invalid, &
               ' numerical trials; first reason: ', obj%first_error
            fitted = x
            ok = .true.
            msg = ''
            return
         end if
         if (attempt == 2) then
            ok = .false.
            write (buf, '(a,es10.3,a,es10.3,a,g12.5)') 'premium mismatch after restart: difference ', delta(worst), &
               ', tolerance ', self%tolerance(worst), ', fit cutoff ', plan%edges(size(plan%edges))
            msg = trim(buf)
            fitted = x
            return
         end if
         plan = finer

      end do
   contains
      pure function merge_sorted(a, b) result(c)
         real(dp), intent(in) :: a(:), b(:)
         real(dp) :: c(size(a) + size(b))
         integer :: ia, ib, ic
         ia = 1; ib = 1
         do ic = 1, size(c)
            if (ib > size(b)) then
               c(ic) = a(ia); ia = ia + 1
            else if (ia > size(a)) then
               c(ic) = b(ib); ib = ib + 1
            else if (a(ia) <= b(ib)) then
               c(ic) = a(ia); ia = ia + 1
            else
               c(ic) = b(ib); ib = ib + 1
            end if
         end do
      end function merge_sorted
   end subroutine cal_fit

end module svm_fourier_calibration
