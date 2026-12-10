!> Generic one-dimensional finite-difference PDEs for a*u_xx + b*u_x - r*u: coefficients,
!> typed boundaries (natural, Dirichlet, linear extrapolation), the backward generator on
!> nonuniform grids with a monotone drift fallback and its quadrature-weighted forward
!> adjoint, per-step diagnostics, and theta time stepping of backward values or forward
!> densities over an exact caller-supplied time grid.
!>
!> Translates stochvolmodels/pde_solvers/{coefficients,boundaries,operators_1d,
!> diagnostics,solver_1d}.py and _prepared_forward.py. An optional exponential jump process
!> adds a compound-Poisson half step on either side of each theta step.
!> Invalid input and singular systems stop with a message (Python raises).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_1d
   use svm_kinds, only: dp, nan, is_finite
   use svm_utils, only: searchsorted_left
   use svm_pde_grids, only: grid1d_t, PDE_FORWARD, PDE_BACKWARD
   use svm_pde_tridiagonal, only: tridiag_t
   use svm_pde_jumps, only: exponential_jump_process_t, exponential_jump_step_t
   implicit none
   private

   public :: PDE_FORWARD, PDE_BACKWARD
   !> boundary kinds
   integer, parameter, public :: BC_NATURAL = 0, BC_DIRICHLET = 1, BC_LINEAR_EXTRAPOLATION = 2
   !> drift stencils
   integer, parameter, public :: DRIFT_CENTERED = 1, DRIFT_CENTERED_WITH_FALLBACK = 2
   !> coefficient evaluation time inside a step
   integer, parameter, public :: EVAL_STEP_START = 1, EVAL_MIDPOINT = 2, EVAL_STEP_END = 3

   !> dense coefficients of a*u_xx + b*u_x - r*u
   type, public :: pde1d_coefficients_t
      real(dp), allocatable :: variance(:), drift(:), discount(:)
   end type pde1d_coefficients_t

   !> one boundary: natural, Dirichlet value, or u_b = c + near*u_1 + next*u_2
   !> (relation; geometric extrapolation is resolved on the grid when has_relation = .false.)
   type, public :: boundary_condition_t
      integer :: kind = BC_NATURAL
      real(dp) :: value = 0.0_dp
      logical :: has_relation = .false.
      real(dp) :: relation(3) = 0.0_dp
   end type boundary_condition_t

   type, public :: boundary_pair_t
      type(boundary_condition_t) :: left, right
   end type boundary_pair_t

   !> time-dependent coefficient source; set is_time_dependent = .false. to build the operator once
   type, abstract, public :: coefficient_provider_1d_t
      logical :: is_time_dependent = .true.
   contains
      procedure(eval1d_iface), deferred :: evaluate
   end type coefficient_provider_1d_t

   abstract interface
      subroutine eval1d_iface(self, time, grid, coefficients)
         import :: coefficient_provider_1d_t, grid1d_t, pde1d_coefficients_t, dp
         class(coefficient_provider_1d_t), intent(in) :: self
         real(dp), intent(in) :: time
         type(grid1d_t), intent(in) :: grid
         type(pde1d_coefficients_t), intent(out) :: coefficients
      end subroutine eval1d_iface
   end interface

   type, extends(coefficient_provider_1d_t), public :: static_provider_1d_t
      type(pde1d_coefficients_t) :: coefficients
   contains
      procedure :: evaluate => static1d_evaluate
   end type static_provider_1d_t

   !> backward generator and its weighted adjoint
   type, public :: operator1d_t
      type(pde1d_coefficients_t) :: coefficients
      type(boundary_pair_t) :: boundaries
      type(tridiag_t) :: backward, forward
      integer, allocatable :: drift_stencil(:)   !< 0 centered, +1/-1 one-sided
   contains
      procedure :: generator => op_generator
      procedure :: implicit_matrix => op_implicit_matrix
      procedure :: one_sided_nodes => op_one_sided
   end type operator1d_t

   type, public :: theta_config_t
      real(dp) :: theta = 1.0_dp
      integer :: coefficient_evaluation = EVAL_MIDPOINT
      integer :: drift_discretization = DRIFT_CENTERED_WITH_FALLBACK
      real(dp) :: monotonicity_tolerance = -1.0_dp   !< negative: scale-aware default
   end type theta_config_t

   !> forward-density validation and optional renormalization
   type, public :: density_policy_t
      real(dp) :: negativity_tolerance = 1.0e-12_dp
      real(dp) :: mass_error_tolerance = 1.0e-12_dp
      logical :: renormalize = .false.
      logical :: fail_on_violation = .false.
   end type density_policy_t

   !> diagnostics of one accepted step; forward-only fields are NaN for backward steps
   type, public :: pde_diagnostics_t
      integer :: step_index = 0, direction = PDE_FORWARD
      real(dp) :: time_start = 0.0_dp, time_end = 0.0_dp, coefficient_time = 0.0_dp
      real(dp) :: minimum_value = 0.0_dp, maximum_value = 0.0_dp
      real(dp) :: raw_mass, mass, expected_mass, mass_error, negative_mass, first_moment
      real(dp) :: left_boundary_flux, right_boundary_flux
      real(dp) :: left_boundary_residual = 0.0_dp, right_boundary_residual = 0.0_dp
      integer :: one_sided_nodes = 0
      real(dp) :: minimum_variance = 0.0_dp, maximum_variance = 0.0_dp
      real(dp) :: minimum_drift = 0.0_dp, maximum_drift = 0.0_dp
      real(dp) :: minimum_discount = 0.0_dp, maximum_discount = 0.0_dp
      logical :: renormalized = .false.
      logical :: negative_tolerance_exceeded = .false., mass_tolerance_exceeded = .false.
      real(dp) :: jump_killed_mass, jump_truncated_probability   !< NaN without jumps
   end type pde_diagnostics_t

   !> final state, saved states (in arrival order) and per-step diagnostics
   type, public :: pde_solution_1d_t
      real(dp), allocatable :: values(:)
      real(dp) :: time = 0.0_dp
      integer :: direction = PDE_FORWARD
      real(dp), allocatable :: time_grid(:)
      type(pde_diagnostics_t), allocatable :: diagnostics(:)
      real(dp), allocatable :: saved_times(:)
      real(dp), allocatable :: saved_values(:, :)   !< (n_nodes, n_saved)
   end type pde_solution_1d_t

   type, public :: pde1d_solver_t
      type(theta_config_t) :: config
      type(density_policy_t) :: density_policy
   contains
      procedure :: solve => solver1d_solve
   end type pde1d_solver_t

   !> forward theta steps of a static 1-D generator, reusing the LU of each exact step size
   !> (PreparedForwardSteps); no mass renormalization
   type, public :: prepared_forward_steps_t
      type(operator1d_t) :: operator
      real(dp), allocatable :: weights(:)
      real(dp), allocatable :: keys(:, :)                    !< (theta, dt) of the cached factors
      real(dp), allocatable :: mult(:, :), pivots(:, :), upper(:, :)
   contains
      procedure :: advance => pfs_advance
   end type prepared_forward_steps_t

   public :: pde1d_constant_coefficients, check_coefficients_1d
   public :: natural_boundary, dirichlet_boundary, linear_extrapolation_boundary, linear_relation_boundary
   public :: pair_natural, pair_dirichlet, pair_linear_extrapolation, pair_on_grid
   public :: build_operator1d, boundary_residuals, enforce_prescribed_boundaries, eliminate_endpoint
   public :: boundary_relation, validated_time_grid, resolve_save_indices, coefficient_time
   public :: weighted_adjoint_residual, new_prepared_forward_steps

contains

   function pde1d_constant_coefficients(n, variance, drift, discount) result(c)
      integer, intent(in) :: n
      real(dp), intent(in) :: variance, drift, discount
      type(pde1d_coefficients_t) :: c
      if (n < 3) error stop 'size must be an integer of at least three'
      allocate (c%variance(n), c%drift(n), c%discount(n))
      c%variance = variance
      c%drift = drift
      c%discount = discount
      call check_coefficients_1d(c)
   end function pde1d_constant_coefficients

   subroutine check_coefficients_1d(c)
      type(pde1d_coefficients_t), intent(in) :: c
      if (size(c%drift) /= size(c%variance) .or. size(c%discount) /= size(c%variance)) &
         error stop 'all 1-D coefficient arrays must have the same shape'
      if (size(c%variance) < 3) error stop '1-D coefficient arrays must contain at least three points'
      if (.not. (all(is_finite(c%variance)) .and. all(is_finite(c%drift)) .and. all(is_finite(c%discount)))) &
         error stop '1-D coefficients must contain only finite values'
      if (any(c%variance < 0.0_dp)) error stop 'variance must be non-negative'
   end subroutine check_coefficients_1d

   subroutine static1d_evaluate(self, time, grid, coefficients)
      class(static_provider_1d_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(grid1d_t), intent(in) :: grid
      type(pde1d_coefficients_t), intent(out) :: coefficients
      if (.not. is_finite(time)) error stop 'evaluation time must be finite'
      if (size(self%coefficients%variance) /= grid%size()) error stop 'coefficient shape does not match grid size'
      coefficients = self%coefficients
   end subroutine static1d_evaluate

   ! ---------------------------------------------------------------- boundaries

   pure function natural_boundary() result(b)
      type(boundary_condition_t) :: b
      b%kind = BC_NATURAL
   end function natural_boundary

   function dirichlet_boundary(value) result(b)
      real(dp), intent(in) :: value
      type(boundary_condition_t) :: b
      if (.not. is_finite(value)) error stop 'Dirichlet boundary value must be finite'
      b%kind = BC_DIRICHLET
      b%value = value
   end function dirichlet_boundary

   !> grid-aware linear extrapolation from the two adjacent nodes
   pure function linear_extrapolation_boundary() result(b)
      type(boundary_condition_t) :: b
      b%kind = BC_LINEAR_EXTRAPOLATION
   end function linear_extrapolation_boundary

   !> explicit relation u_b = constant + near*u_near + next_near*u_next
   function linear_relation_boundary(constant, near, next_near) result(b)
      real(dp), intent(in) :: constant, near, next_near
      type(boundary_condition_t) :: b
      if (.not. (is_finite(constant) .and. is_finite(near) .and. is_finite(next_near))) &
         error stop 'linear-extrapolation relation must be finite'
      b%kind = BC_LINEAR_EXTRAPOLATION
      b%has_relation = .true.
      b%relation = [constant, near, next_near]
   end function linear_relation_boundary

   pure function pair_natural() result(p)
      type(boundary_pair_t) :: p
      p%left = natural_boundary()
      p%right = natural_boundary()
   end function pair_natural

   function pair_dirichlet(left_value, right_value) result(p)
      real(dp), intent(in) :: left_value, right_value
      type(boundary_pair_t) :: p
      p%left = dirichlet_boundary(left_value)
      p%right = dirichlet_boundary(right_value)
   end function pair_dirichlet

   pure function pair_linear_extrapolation() result(p)
      type(boundary_pair_t) :: p
      p%left = linear_extrapolation_boundary()
      p%right = linear_extrapolation_boundary()
   end function pair_linear_extrapolation

   !> bind geometric extrapolation to each endpoint's two adjacent spacings
   function pair_on_grid(p, grid) result(q)
      type(boundary_pair_t), intent(in) :: p
      type(grid1d_t), intent(in) :: grid
      type(boundary_pair_t) :: q
      real(dp) :: ratio
      integer :: n
      q = p
      n = size(grid%spacings)
      if (p%left%kind == BC_LINEAR_EXTRAPOLATION .and. .not. p%left%has_relation) then
         if (grid%size() < 4) error stop 'linear-extrapolation boundaries require at least four grid nodes'
         ratio = grid%spacings(1)/grid%spacings(2)
         q%left = linear_relation_boundary(0.0_dp, 1.0_dp + ratio, -ratio)
      end if
      if (p%right%kind == BC_LINEAR_EXTRAPOLATION .and. .not. p%right%has_relation) then
         if (grid%size() < 4) error stop 'linear-extrapolation boundaries require at least four grid nodes'
         ratio = grid%spacings(n)/grid%spacings(n - 1)
         q%right = linear_relation_boundary(0.0_dp, 1.0_dp + ratio, -ratio)
      end if
   end function pair_on_grid

   !> boundary value as an affine relation (constant, near, next) of interior nodes
   function boundary_relation(c) result(r)
      type(boundary_condition_t), intent(in) :: c
      real(dp) :: r(3)
      select case (c%kind)
      case (BC_DIRICHLET)
         r = [c%value, 0.0_dp, 0.0_dp]
      case (BC_LINEAR_EXTRAPOLATION)
         if (.not. c%has_relation) error stop 'grid is required for geometric linear extrapolation'
         r = c%relation
      case default
         error stop 'natural boundaries do not define an elimination relation'
      end select
   end function boundary_relation

   !> prescribed boundary values of a backward state
   function enforce_prescribed_boundaries(values, b) result(r)
      real(dp), intent(in) :: values(:)
      type(boundary_pair_t), intent(in) :: b
      real(dp) :: r(size(values))
      real(dp) :: rel(3)
      integer :: n
      n = size(values)
      r = values
      if ((b%left%kind == BC_LINEAR_EXTRAPOLATION .or. b%right%kind == BC_LINEAR_EXTRAPOLATION) .and. n < 4) &
         error stop 'linear-extrapolation boundaries require at least four grid nodes'
      if (b%left%kind /= BC_NATURAL) then
         rel = boundary_relation(b%left)
         r(1) = rel(1) + rel(2)*r(2) + rel(3)*r(3)
      end if
      if (b%right%kind /= BC_NATURAL) then
         rel = boundary_relation(b%right)
         r(n) = rel(1) + rel(2)*r(n - 1) + rel(3)*r(n - 2)
      end if
   end function enforce_prescribed_boundaries

   !> eliminate an affine endpoint from a line ordered from that endpoint:
   !> diagonal(1) and off_diagonal(1) absorb the coupling; returns the RHS shift
   function eliminate_endpoint(diagonal, off_diagonal, coupling, c) result(shift)
      real(dp), intent(inout) :: diagonal, off_diagonal
      real(dp), intent(in) :: coupling
      type(boundary_condition_t), intent(in) :: c
      real(dp) :: shift
      real(dp) :: rel(3)
      rel = boundary_relation(c)
      diagonal = diagonal + coupling*rel(2)
      if (rel(3) /= 0.0_dp) off_diagonal = off_diagonal + coupling*rel(3)
      shift = coupling*rel(1)
   end function eliminate_endpoint

   !> residuals of the boundary conditions of a state
   subroutine boundary_residuals(values, b, left, right)
      real(dp), intent(in) :: values(:)
      type(boundary_pair_t), intent(in) :: b
      real(dp), intent(out) :: left, right
      real(dp) :: rel(3)
      integer :: n
      n = size(values)
      left = 0.0_dp; right = 0.0_dp
      if (b%left%kind /= BC_NATURAL) then
         rel = boundary_relation(b%left)
         left = values(1) - (rel(1) + rel(2)*values(2) + rel(3)*values(3))
         if (b%left%kind == BC_DIRICHLET) left = values(1) - b%left%value
      end if
      if (b%right%kind /= BC_NATURAL) then
         rel = boundary_relation(b%right)
         right = values(n) - (rel(1) + rel(2)*values(n - 1) + rel(3)*values(n - 2))
         if (b%right%kind == BC_DIRICHLET) right = values(n) - b%right%value
      end if
   end subroutine boundary_residuals

   ! ---------------------------------------------------------------- operator

   !> backward generator with second-order nonuniform stencils; with the fallback policy a
   !> centred drift is replaced by the sign-preserving one-sided stencil whenever either
   !> off-diagonal would be negative. The forward operator is the weighted adjoint.
   function build_operator1d(grid, coefficients, boundaries, drift_discretization, monotonicity_tolerance) &
      result(op)
      type(grid1d_t), intent(in) :: grid
      type(pde1d_coefficients_t), intent(in) :: coefficients
      type(boundary_pair_t), intent(in) :: boundaries
      integer, intent(in), optional :: drift_discretization
      real(dp), intent(in), optional :: monotonicity_tolerance
      type(operator1d_t) :: op
      real(dp), allocatable :: lower(:), diagonal(:), upper(:), w(:)
      real(dp) :: tol, hl, hr, hs, sl, sr, sc, fl, fc, fr, var, drift, disc, rl, rd, ru
      integer :: n, i, dd
      n = grid%size()
      if (size(coefficients%variance) /= n) error stop 'coefficient shape does not match grid size'
      dd = DRIFT_CENTERED_WITH_FALLBACK
      if (present(drift_discretization)) dd = drift_discretization
      tol = -1.0_dp
      if (present(monotonicity_tolerance)) tol = monotonicity_tolerance
      if (tol < 0.0_dp) then
         hs = minval(grid%spacings)
         tol = 64.0_dp*epsilon(1.0_dp)*max(1.0_dp, maxval(coefficients%variance)/hs**2, &
                                           maxval(abs(coefficients%drift))/hs)
      end if
      allocate (lower(n - 1), diagonal(n), upper(n - 1), op%drift_stencil(n))
      lower = 0.0_dp; diagonal = 0.0_dp; upper = 0.0_dp; op%drift_stencil = 0
      do i = 2, n - 1
         hl = grid%nodes(i) - grid%nodes(i - 1)
         hr = grid%nodes(i + 1) - grid%nodes(i)
         hs = hl + hr
         sl = 2.0_dp/(hl*hs)
         sr = 2.0_dp/(hr*hs)
         sc = -(sl + sr)
         fl = -hr/(hl*hs)
         fc = (hr - hl)/(hl*hr)
         fr = hl/(hr*hs)
         var = coefficients%variance(i)
         drift = coefficients%drift(i)
         disc = coefficients%discount(i)
         rl = var*sl + drift*fl
         rd = var*sc + drift*fc - disc
         ru = var*sr + drift*fr
         if (dd == DRIFT_CENTERED_WITH_FALLBACK) then
            if (rl < -tol .or. ru < -tol) then
               if (drift > 0.0_dp) then
                  rl = var*sl
                  ru = var*sr + drift/hr
                  op%drift_stencil(i) = 1
               else if (drift < 0.0_dp) then
                  rl = var*sl - drift/hl
                  ru = var*sr
                  op%drift_stencil(i) = -1
               end if
            end if
            rl = max(0.0_dp, rl)
            ru = max(0.0_dp, ru)
            rd = -disc - rl - ru
         end if
         lower(i - 1) = rl
         diagonal(i) = rd
         upper(i) = ru
      end do
      diagonal(1) = 0.0_dp
      if (boundaries%left%kind == BC_NATURAL) diagonal(1) = -coefficients%discount(1)
      diagonal(n) = 0.0_dp
      if (boundaries%right%kind == BC_NATURAL) diagonal(n) = -coefficients%discount(n)
      op%backward = tridiag_t(lower, diagonal, upper)
      w = grid%weights
      op%forward = tridiag_t(upper*w(:n - 1)/w(2:), diagonal, lower*w(2:)/w(:n - 1))
      op%coefficients = coefficients
      op%boundaries = pair_on_grid(boundaries, grid)
   end function build_operator1d

   function op_generator(self, direction) result(g)
      class(operator1d_t), intent(in) :: self
      integer, intent(in) :: direction
      type(tridiag_t) :: g
      if (direction == PDE_BACKWARD) then
         g = self%backward
      else
         g = self%forward
      end if
   end function op_generator

   !> I - theta*step*A for the requested generator
   function op_implicit_matrix(self, direction, step_size, theta) result(m)
      class(operator1d_t), intent(in) :: self
      integer, intent(in) :: direction
      real(dp), intent(in) :: step_size, theta
      type(tridiag_t) :: m, g
      real(dp) :: scale
      if (.not. is_finite(step_size) .or. step_size <= 0.0_dp) error stop 'step_size must be finite and positive'
      if (theta < 0.0_dp .or. theta > 1.0_dp) error stop 'theta must be finite and in [0, 1]'
      g = self%generator(direction)
      scale = theta*step_size
      m = tridiag_t(-scale*g%lower, 1.0_dp - scale*g%diagonal, -scale*g%upper)
   end function op_implicit_matrix

   pure integer function op_one_sided(self)
      class(operator1d_t), intent(in) :: self
      op_one_sided = count(self%drift_stencil /= 0)
   end function op_one_sided

   !> |<density, A u> - <A* density, u>| in the grid quadrature
   function weighted_adjoint_residual(op, grid, backward_values, forward_values) result(r)
      type(operator1d_t), intent(in) :: op
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: backward_values(:), forward_values(:)
      real(dp) :: r
      r = abs(grid%integrate(forward_values*op%backward%apply(backward_values)) - &
              grid%integrate(backward_values*op%forward%apply(forward_values)))
   end function weighted_adjoint_residual

   ! ---------------------------------------------------------------- solver

   function validated_time_grid(values) result(t)
      real(dp), intent(in) :: values(:)
      real(dp), allocatable :: t(:)
      integer :: n
      n = size(values)
      if (n < 2) error stop 'time_grid must contain at least two times'
      if (.not. all(is_finite(values))) error stop 'time_grid must contain only finite values'
      if (any(values(2:) - values(:n - 1) <= 0.0_dp)) error stop 'time_grid must be strictly increasing'
      t = values
   end function validated_time_grid

   !> time-grid indices of the requested save times (exact, or within 64 eps of one node)
   function resolve_save_indices(times, save_times) result(idx)
      real(dp), intent(in) :: times(:), save_times(:)
      logical :: idx(size(times))
      real(dp) :: tol
      integer :: k, i, m
      idx = .false.
      tol = 64.0_dp*epsilon(1.0_dp)*max(1.0_dp, maxval(abs(times)))
      do k = 1, size(save_times)
         i = searchsorted_left(times, save_times(k))
         if (i <= size(times)) then
            if (times(i) == save_times(k)) then
               idx(i) = .true.
               cycle
            end if
         end if
         m = count(abs(times - save_times(k)) <= tol)
         if (m /= 1) error stop 'saved time is not an exact member of time_grid'
         idx(findloc(abs(times - save_times(k)) <= tol, .true., dim=1)) = .true.
      end do
   end function resolve_save_indices

   pure real(dp) function coefficient_time(evaluation, time_start, time_end)
      integer, intent(in) :: evaluation
      real(dp), intent(in) :: time_start, time_end
      select case (evaluation)
      case (EVAL_STEP_START)
         coefficient_time = time_start
      case (EVAL_STEP_END)
         coefficient_time = time_end
      case default
         coefficient_time = 0.5_dp*(time_start + time_end)
      end select
   end function coefficient_time

   !> one implicit backward line system with typed boundaries
   function solve_backward_system(m, rhs, b) result(x)
      type(tridiag_t), intent(in) :: m
      real(dp), intent(in) :: rhs(:)
      type(boundary_pair_t), intent(in) :: b
      real(dp) :: x(size(rhs))
      real(dp), allocatable :: rr(:), rd(:), rl(:), ru(:)
      real(dp) :: dummy
      integer :: n, first, last, k
      n = m%size()
      if (n < 4 .and. (b%left%kind == BC_LINEAR_EXTRAPOLATION .or. b%right%kind == BC_LINEAR_EXTRAPOLATION)) &
         error stop 'linear-extrapolation boundaries require at least four grid nodes'
      first = 1
      if (b%left%kind /= BC_NATURAL) first = 2
      last = n
      if (b%right%kind /= BC_NATURAL) last = n - 1
      rr = rhs(first:last)
      rd = m%diagonal(first:last)
      rl = m%lower(first:last - 1)
      ru = m%upper(first:last - 1)
      k = size(rd)
      dummy = 0.0_dp
      if (b%left%kind /= BC_NATURAL) then
         if (k > 1) then
            rr(1) = rr(1) - eliminate_endpoint(rd(1), ru(1), m%lower(1), b%left)
         else
            rr(1) = rr(1) - eliminate_endpoint(rd(1), dummy, m%lower(1), b%left)
         end if
      end if
      if (b%right%kind /= BC_NATURAL) then
         if (k > 1) then
            rr(k) = rr(k) - eliminate_endpoint(rd(k), rl(k - 1), m%upper(n - 1), b%right)
         else
            rr(k) = rr(k) - eliminate_endpoint(rd(k), dummy, m%upper(n - 1), b%right)
         end if
      end if
      x = 0.0_dp
      if (k == 1) then
         if (rd(1) == 0.0_dp) error stop 'backward boundary system has a zero scalar pivot'
         x(first) = rr(1)/rd(1)
      else
         block
            type(tridiag_t) :: reduced
            reduced = tridiag_t(rl, rd, ru)
            x(first:last) = reduced%solve(rr)
         end block
      end if
      x = enforce_prescribed_boundaries(x, b)
   end function solve_backward_system

   !> diagnostics of an accepted step without changing the state (make_step_diagnostics)
   function make_step_diagnostics(step_index, time_start, time_end, coef_time, direction, grid, op, b, values, &
                                  raw_values, expected_mass, renormalized, negativity_tolerance, &
                                  mass_error_tolerance, jump_killed_mass, jump_truncated_probability) result(d)
      integer, intent(in) :: step_index, direction
      real(dp), intent(in) :: time_start, time_end, coef_time
      type(grid1d_t), intent(in) :: grid
      type(operator1d_t), intent(in) :: op
      type(boundary_pair_t), intent(in) :: b
      real(dp), intent(in) :: values(:), raw_values(:), expected_mass, negativity_tolerance, mass_error_tolerance
      logical, intent(in) :: renormalized
      real(dp), intent(in) :: jump_killed_mass, jump_truncated_probability
      type(pde_diagnostics_t) :: d
      real(dp), allocatable :: rate(:)
      integer :: n
      n = size(values)
      d%step_index = step_index
      d%time_start = time_start
      d%time_end = time_end
      d%coefficient_time = coef_time
      d%direction = direction
      d%raw_mass = nan(); d%mass = nan(); d%expected_mass = nan(); d%mass_error = nan()
      d%negative_mass = nan(); d%first_moment = nan()
      d%left_boundary_flux = nan(); d%right_boundary_flux = nan()
      if (direction == PDE_FORWARD) then
         d%raw_mass = grid%integrate(raw_values)
         d%mass = grid%integrate(values)
         d%expected_mass = expected_mass
         d%mass_error = d%raw_mass - expected_mass
         d%negative_mass = -grid%integrate(min(raw_values, 0.0_dp))
         d%first_moment = grid%integrate(grid%nodes*values)
         rate = op%forward%apply(raw_values)
         d%left_boundary_flux = grid%weights(1)*rate(1)
         d%right_boundary_flux = grid%weights(n)*rate(n)
         d%negative_tolerance_exceeded = d%negative_mass > negativity_tolerance
         d%mass_tolerance_exceeded = abs(d%mass_error) > mass_error_tolerance
      end if
      call boundary_residuals(values, pair_on_grid(b, grid), d%left_boundary_residual, d%right_boundary_residual)
      d%minimum_value = minval(values)
      d%maximum_value = maxval(values)
      d%one_sided_nodes = op%one_sided_nodes()
      d%minimum_variance = minval(op%coefficients%variance)
      d%maximum_variance = maxval(op%coefficients%variance)
      d%minimum_drift = minval(op%coefficients%drift)
      d%maximum_drift = maxval(op%coefficients%drift)
      d%minimum_discount = minval(op%coefficients%discount)
      d%maximum_discount = maxval(op%coefficients%discount)
      d%renormalized = renormalized
      d%jump_killed_mass = jump_killed_mass
      d%jump_truncated_probability = jump_truncated_probability
   end function make_step_diagnostics

   !> propagate an initial density forward or a terminal value backward over time_grid;
   !> save_times must be members of time_grid. Forward propagation requires natural boundaries.
   !> An optional exponential jump process applies a Poisson half step before and after each
   !> theta step; supply any model drift compensation in the coefficients.
   function solver1d_solve(self, grid, provider, boundaries, direction, time_grid, values, save_times, jump) &
      result(sol)
      class(pde1d_solver_t), intent(in) :: self
      type(grid1d_t), intent(in) :: grid
      class(coefficient_provider_1d_t), intent(in) :: provider
      type(boundary_pair_t), intent(in) :: boundaries
      integer, intent(in) :: direction
      real(dp), intent(in) :: time_grid(:), values(:)
      real(dp), intent(in), optional :: save_times(:)
      type(exponential_jump_process_t), intent(in), optional :: jump
      type(pde_solution_1d_t) :: sol
      type(boundary_pair_t) :: b
      type(exponential_jump_step_t) :: first, second
      real(dp), allocatable :: times(:), state(:), rhs(:), diffused(:), saved(:, :), saved_t(:), dinput(:), raw(:)
      real(dp) :: killed, tail
      logical, allocatable :: save_idx(:)
      type(pde1d_coefficients_t) :: coefficients
      type(operator1d_t) :: op
      type(tridiag_t) :: generator, implicit
      logical :: have_op, renormalized
      integer :: n_steps, step, interval, arrival, n_saved, n
      real(dp) :: t0, t1, h, ct, expected, previous_mass, old_discount_mass, new_discount_mass, raw_mass
      if (direction == PDE_FORWARD .and. (boundaries%left%kind /= BC_NATURAL .or. &
                                          boundaries%right%kind /= BC_NATURAL)) &
         error stop 'forward propagation currently requires natural boundaries derived by adjoint'
      n = grid%size()
      if (size(values) /= n) error stop 'values do not match the grid size'
      if (.not. all(is_finite(values))) error stop 'values must contain only finite values'
      if (present(jump)) call jump%validate_grid_1d(grid)
      b = pair_on_grid(boundaries, grid)
      times = validated_time_grid(time_grid)
      state = values
      if (direction == PDE_BACKWARD) state = enforce_prescribed_boundaries(state, b)
      allocate (save_idx(size(times)))
      save_idx = .false.
      if (present(save_times)) save_idx = resolve_save_indices(times, save_times)
      allocate (saved(n, count(save_idx)), saved_t(count(save_idx)))
      n_saved = 0
      if (direction == PDE_FORWARD) then
         if (save_idx(1)) call push(times(1))
      else
         if (save_idx(size(times))) call push(times(size(times)))
      end if
      n_steps = size(times) - 1
      allocate (sol%diagnostics(n_steps))
      have_op = .false.
      do step = 1, n_steps
         if (direction == PDE_FORWARD) then
            interval = step
         else
            interval = n_steps - step + 1
         end if
         t0 = times(interval)
         t1 = times(interval + 1)
         h = t1 - t0
         ct = coefficient_time(self%config%coefficient_evaluation, t0, t1)
         if (provider%is_time_dependent .or. .not. have_op) then
            call provider%evaluate(ct, grid, coefficients)
            call check_coefficients_1d(coefficients)
            if (self%config%monotonicity_tolerance >= 0.0_dp) then
               op = build_operator1d(grid, coefficients, b, self%config%drift_discretization, &
                                     self%config%monotonicity_tolerance)
            else
               op = build_operator1d(grid, coefficients, b, self%config%drift_discretization)
            end if
            have_op = .true.
         end if
         dinput = state
         if (present(jump)) then
            first = jump%poisson_step(reshape(state, [n, 1]), direction, 0.5_dp*h)
            dinput = first%values(:, 1)
            if (direction == PDE_BACKWARD) dinput = enforce_prescribed_boundaries(dinput, b)
         end if
         generator = op%generator(direction)
         rhs = dinput + (1.0_dp - self%config%theta)*h*generator%apply(dinput)
         implicit = op%implicit_matrix(direction, h, self%config%theta)
         if (direction == PDE_FORWARD) then
            diffused = implicit%solve(rhs)
         else
            diffused = solve_backward_system(implicit, rhs, b)
         end if
         raw = diffused
         killed = nan()
         tail = nan()
         if (present(jump)) then
            second = jump%poisson_step(reshape(diffused, [n, 1]), direction, 0.5_dp*h)
            raw = second%values(:, 1)
            tail = first%truncated_probability*(2.0_dp - first%truncated_probability)
            if (direction == PDE_FORWARD) then
               killed = first%killed_mass + second%killed_mass
            else
               raw = enforce_prescribed_boundaries(raw, b)
            end if
         end if
         renormalized = .false.
         expected = nan()
         if (direction == PDE_FORWARD) then
            previous_mass = grid%integrate(state)
            old_discount_mass = grid%integrate(op%coefficients%discount*dinput)
            new_discount_mass = grid%integrate(op%coefficients%discount*diffused)
            expected = previous_mass - h*((1.0_dp - self%config%theta)*old_discount_mass + &
                                          self%config%theta*new_discount_mass)
            if (present(jump)) expected = expected - killed
            if (self%density_policy%renormalize) then
               raw_mass = grid%integrate(raw)
               if (.not. is_finite(raw_mass) .or. abs(raw_mass) <= tiny(1.0_dp)) &
                  error stop 'cannot renormalize a density with zero or non-finite mass'
               if (.not. is_finite(expected)) error stop 'cannot renormalize to a non-finite expected mass'
               state = raw*(expected/raw_mass)
               renormalized = .true.
            else
               state = raw
            end if
         else
            state = raw
         end if
         sol%diagnostics(step) = make_step_diagnostics(step - 1, t0, t1, ct, direction, grid, op, b, state, &
                                                       raw, expected, renormalized, &
                                                       self%density_policy%negativity_tolerance, &
                                                       self%density_policy%mass_error_tolerance, killed, tail)
         if (self%density_policy%fail_on_violation .and. (sol%diagnostics(step)%negative_tolerance_exceeded .or. &
                                                          sol%diagnostics(step)%mass_tolerance_exceeded)) &
            error stop 'forward density violated the configured negativity or mass tolerance'
         if (direction == PDE_FORWARD) then
            arrival = interval + 1
         else
            arrival = interval
         end if
         if (save_idx(arrival)) call push(times(arrival))
      end do
      sol%values = state
      if (direction == PDE_FORWARD) then
         sol%time = times(size(times))
      else
         sol%time = times(1)
      end if
      sol%direction = direction
      sol%time_grid = times
      sol%saved_times = saved_t
      sol%saved_values = saved
   contains
      subroutine push(t)
         real(dp), intent(in) :: t
         n_saved = n_saved + 1
         saved(:, n_saved) = state
         saved_t(n_saved) = t
      end subroutine push
   end function solver1d_solve

   function new_prepared_forward_steps(grid, provider, boundaries) result(p)
      type(grid1d_t), intent(in) :: grid
      class(coefficient_provider_1d_t), intent(in) :: provider
      type(boundary_pair_t), intent(in) :: boundaries
      type(prepared_forward_steps_t) :: p
      type(pde1d_coefficients_t) :: c
      call provider%evaluate(0.0_dp, grid, c)
      call check_coefficients_1d(c)
      p%operator = build_operator1d(grid, c, boundaries)
      p%weights = grid%weights
      allocate (p%keys(2, 0), p%mult(grid%size() - 1, 0), p%pivots(grid%size(), 0), p%upper(grid%size() - 1, 0))
   end function new_prepared_forward_steps

   !> advance density in place over times; returns the largest negative mass across the steps
   real(dp) function pfs_advance(self, times, theta, density) result(peak)
      class(prepared_forward_steps_t), intent(inout) :: self
      real(dp), intent(in) :: times(:), theta
      real(dp), intent(inout) :: density(:)
      type(tridiag_t) :: m
      real(dp), allocatable :: rhs(:)
      real(dp) :: dt, scale, tol, explicit, v, negative
      integer :: s, k, j, n
      n = size(density)
      allocate (rhs(n))
      peak = 0.0_dp
      do s = 1, size(times) - 1
         dt = times(s + 1) - times(s)
         k = 0
         do j = 1, size(self%keys, 2)
            if (self%keys(1, j) == theta .and. self%keys(2, j) == dt) k = j
         end do
         if (k == 0) then
            m = self%operator%implicit_matrix(PDE_FORWARD, dt, theta)
            scale = max(1.0_dp, maxval(abs(m%diagonal)), maxval(abs(m%lower)), maxval(abs(m%upper)))
            tol = 64.0_dp*epsilon(1.0_dp)*scale*real(n, dp)
            self%keys = reshape([self%keys, theta, dt], [2, size(self%keys, 2) + 1])
            self%mult = reshape([self%mult, m%lower], [n - 1, size(self%keys, 2)])
            self%pivots = reshape([self%pivots, m%diagonal], [n, size(self%keys, 2)])
            self%upper = reshape([self%upper, m%upper], [n - 1, size(self%keys, 2)])
            k = size(self%keys, 2)
            do j = 1, n - 1
               if (abs(self%pivots(j, k)) <= tol) error stop 'near-zero pivot in prepared forward step'
               self%mult(j, k) = m%lower(j)/self%pivots(j, k)
               self%pivots(j + 1, k) = self%pivots(j + 1, k) - self%mult(j, k)*m%upper(j)
            end do
            if (abs(self%pivots(n, k)) <= tol) error stop 'near-zero pivot in prepared forward step'
         end if
         explicit = (1.0_dp - theta)*dt
         do j = 1, n
            v = self%operator%forward%diagonal(j)*density(j)
            if (j < n) v = v + self%operator%forward%upper(j)*density(j + 1)
            if (j > 1) v = v + self%operator%forward%lower(j - 1)*density(j - 1)
            rhs(j) = density(j) + explicit*v
         end do
         do j = 2, n
            rhs(j) = rhs(j) - self%mult(j - 1, k)*rhs(j - 1)
         end do
         density(n) = rhs(n)/self%pivots(n, k)
         negative = min(density(n), 0.0_dp)*self%weights(n)
         do j = n - 1, 1, -1
            density(j) = (rhs(j) - self%upper(j, k)*density(j + 1))/self%pivots(j, k)
            negative = negative + min(density(j), 0.0_dp)*self%weights(j)
         end do
         peak = max(peak, -negative)
      end do
      if (.not. all(is_finite(density))) error stop 'non-finite prepared forward density'
   end function pfs_advance

end module svm_pde_1d
