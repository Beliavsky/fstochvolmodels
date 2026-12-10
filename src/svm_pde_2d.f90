!> Generic two-dimensional finite-difference PDEs on tensor grids:
!>    a_x u_xx + b_x u_x + a_y u_yy + b_y u_y + c u_xy - r u,
!> split as A = A0 + A1 + A2 (mixed derivative; x lines; y lines, each with half the
!> discount), advanced by Douglas, Craig-Sneyd or Hundsdorfer-Verwer ADI steps. Forward
!> density steps are the exact tensor-quadrature weighted adjoints of the backward steps,
!> so pricing duality holds at the fully discrete level.
!>
!> Translates stochvolmodels/pde_solvers/{coefficients,operators_2d,adi,solver_2d}.py
!> An optional exponential jump process, or a forward fixed-size x jump, adds a
!> compound-Poisson half step before and after each ADI step.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_2d
   use svm_kinds, only: dp, nan, is_finite
   use svm_pde_grids, only: grid1d_t, tensor_grid2d_t
   use svm_pde_jumps, only: exponential_jump_process_t, exponential_jump_step_t, fixed_x_jump_t, &
                            forward_translation_t, build_forward_translation
   use svm_pde_1d, only: PDE_FORWARD, PDE_BACKWARD, BC_NATURAL, BC_LINEAR_EXTRAPOLATION, &
                         DRIFT_CENTERED_WITH_FALLBACK, EVAL_MIDPOINT, boundary_pair_t, pde1d_coefficients_t, &
                         operator1d_t, build_operator1d, density_policy_t, pair_on_grid, eliminate_endpoint, &
                         enforce_prescribed_boundaries, boundary_residuals, validated_time_grid, &
                         resolve_save_indices, coefficient_time
   implicit none
   private

   integer, parameter, public :: ADI_DOUGLAS = 1, ADI_CRAIG_SNEYD = 2, ADI_HUNDSDORFER_VERWER = 3

   !> dense coefficients; covariance_xy multiplies u_xy directly, so positive
   !> semidefiniteness requires covariance_xy**2 <= 4 variance_x variance_y
   type, public :: pde2d_coefficients_t
      real(dp), allocatable :: variance_x(:, :), drift_x(:, :), variance_y(:, :), drift_y(:, :)
      real(dp), allocatable :: covariance_xy(:, :), discount(:, :)
      real(dp), allocatable :: covariance_psd_margin(:, :)
   end type pde2d_coefficients_t

   type, public :: boundary_set_2d_t
      type(boundary_pair_t) :: x, y
   end type boundary_set_2d_t

   type, abstract, public :: coefficient_provider_2d_t
      logical :: is_time_dependent = .true.
   contains
      procedure(eval2d_iface), deferred :: evaluate
   end type coefficient_provider_2d_t

   abstract interface
      subroutine eval2d_iface(self, time, grid, coefficients)
         import :: coefficient_provider_2d_t, tensor_grid2d_t, pde2d_coefficients_t, dp
         class(coefficient_provider_2d_t), intent(in) :: self
         real(dp), intent(in) :: time
         type(tensor_grid2d_t), intent(in) :: grid
         type(pde2d_coefficients_t), intent(out) :: coefficients
      end subroutine eval2d_iface
   end interface

   type, extends(coefficient_provider_2d_t), public :: static_provider_2d_t
      type(pde2d_coefficients_t) :: coefficients
   contains
      procedure :: evaluate => static2d_evaluate
   end type static_provider_2d_t

   !> Thomas factors of I - scale*A for every line of one axis and direction
   type :: line_factors_t
      real(dp) :: scale = -1.0_dp
      real(dp), allocatable :: multipliers(:, :), pivots(:, :), upper(:, :)   ! (node, line)
      real(dp), allocatable :: left_shift(:), right_shift(:)
      logical :: has_left = .false., has_right = .false.
   end type line_factors_t

   !> bands of one axis and direction stacked as (node, line)
   type :: line_batch_t
      real(dp), allocatable :: lower(:, :), diagonal(:, :), upper(:, :)
      type(boundary_pair_t) :: boundaries
      integer :: first = 1, last = 0
      type(line_factors_t) :: cache
   end type line_batch_t

   !> Douglas splitting A = A0 + A1 + A2 with its weighted-adjoint forward components
   type, public :: split_operator2d_t
      type(tensor_grid2d_t) :: grid
      type(pde2d_coefficients_t) :: coefficients
      type(boundary_set_2d_t) :: boundaries
      type(line_batch_t) :: batches(2, 2)   !< (axis, direction)
      !> first-derivative bands (lower, diagonal, upper) of x and y; forward uses the transpose
      real(dp), allocatable :: dx_l(:), dx_d(:), dx_u(:), dy_l(:), dy_d(:), dy_u(:)
      integer :: one_sided_x_nodes = 0, one_sided_y_nodes = 0
      logical :: has_mixed = .false.
   contains
      procedure :: apply_a0 => so_apply_a0
      procedure :: apply_a1 => so_apply_a1
      procedure :: apply_a2 => so_apply_a2
      procedure :: apply_full => so_apply_full
      procedure :: solve_a1 => so_solve_a1
      procedure :: solve_a2 => so_solve_a2
   end type split_operator2d_t

   type, public :: adi_config_t
      real(dp) :: theta = 0.5_dp
      integer :: scheme = ADI_DOUGLAS
      integer :: coefficient_evaluation = EVAL_MIDPOINT
      integer :: drift_discretization = DRIFT_CENTERED_WITH_FALLBACK
      real(dp) :: monotonicity_tolerance = -1.0_dp
   end type adi_config_t

   !> diagnostics of one accepted step; forward-only fields are NaN for backward steps
   type, public :: pde_diagnostics_2d_t
      integer :: step_index = 0, direction = PDE_FORWARD
      real(dp) :: time_start = 0.0_dp, time_end = 0.0_dp, coefficient_time = 0.0_dp
      real(dp) :: minimum_value = 0.0_dp, maximum_value = 0.0_dp
      real(dp) :: raw_mass, mass, expected_mass, mass_error, negative_mass
      real(dp) :: mean_x, mean_y, variance_x, variance_y, covariance_xy
      real(dp) :: x_left_boundary_rate, x_right_boundary_rate, y_left_boundary_rate, y_right_boundary_rate
      real(dp) :: x_left_boundary_residual = 0.0_dp, x_right_boundary_residual = 0.0_dp
      real(dp) :: y_left_boundary_residual = 0.0_dp, y_right_boundary_residual = 0.0_dp
      integer :: one_sided_x_nodes = 0, one_sided_y_nodes = 0
      real(dp) :: minimum_covariance_psd_margin = 0.0_dp, minimum_discount = 0.0_dp, maximum_discount = 0.0_dp
      logical :: renormalized = .false.
      logical :: negative_tolerance_exceeded = .false., mass_tolerance_exceeded = .false.
      real(dp) :: jump_clamped_mass, jump_killed_mass, jump_truncated_probability   !< NaN without jumps
   end type pde_diagnostics_2d_t

   type, public :: pde_solution_2d_t
      real(dp), allocatable :: values(:, :)
      real(dp) :: time = 0.0_dp
      integer :: direction = PDE_FORWARD
      real(dp), allocatable :: time_grid(:)
      type(pde_diagnostics_2d_t), allocatable :: diagnostics(:)
      real(dp), allocatable :: saved_times(:)
      real(dp), allocatable :: saved_values(:, :, :)   !< (nx, ny, n_saved)
   end type pde_solution_2d_t

   type, public :: pde2d_adi_solver_t
      type(adi_config_t) :: config
      type(density_policy_t) :: density_policy
   contains
      procedure :: solve => solver2d_solve
   end type pde2d_adi_solver_t

   public :: pde2d_constant_coefficients, finalize_coefficients_2d, build_split_operator2d, adi_step
   public :: enforce_boundaries_2d

contains

   ! ---------------------------------------------------------------- coefficients

   !> validate the arrays and compute the covariance PSD margin (PDE2DCoefficients)
   subroutine finalize_coefficients_2d(c)
      type(pde2d_coefficients_t), intent(inout) :: c
      real(dp), allocatable :: limit(:, :), cov(:, :)
      integer :: nx, ny
      nx = size(c%variance_x, 1); ny = size(c%variance_x, 2)
      if (any(shape(c%drift_x) /= [nx, ny]) .or. any(shape(c%variance_y) /= [nx, ny]) .or. &
          any(shape(c%drift_y) /= [nx, ny]) .or. any(shape(c%covariance_xy) /= [nx, ny]) .or. &
          any(shape(c%discount) /= [nx, ny])) error stop 'all 2-D coefficient arrays must have the same shape'
      if (nx < 3 .or. ny < 3) error stop '2-D coefficient arrays must have at least three points per axis'
      if (.not. (all(is_finite(c%variance_x)) .and. all(is_finite(c%drift_x)) .and. all(is_finite(c%variance_y)) &
                 .and. all(is_finite(c%drift_y)) .and. all(is_finite(c%covariance_xy)) .and. &
                 all(is_finite(c%discount)))) error stop '2-D coefficients must contain only finite values'
      if (any(c%variance_x < 0.0_dp) .or. any(c%variance_y < 0.0_dp)) &
         error stop 'variance_x and variance_y must be non-negative'
      cov = abs(c%covariance_xy)
      limit = 2.0_dp*sqrt(c%variance_x)*sqrt(c%variance_y)
      if (any(cov - limit > 32.0_dp*epsilon(1.0_dp)*limit)) &
         error stop 'diffusion covariance matrix must be positive semidefinite'
      allocate (c%covariance_psd_margin(nx, ny))
      c%covariance_psd_margin = 0.0_dp
      where (limit /= cov) c%covariance_psd_margin = (limit - cov)*(limit + cov)
   end subroutine finalize_coefficients_2d

   function pde2d_constant_coefficients(nx, ny, variance_x, drift_x, variance_y, drift_y, covariance_xy, discount) &
      result(c)
      integer, intent(in) :: nx, ny
      real(dp), intent(in) :: variance_x, drift_x, variance_y, drift_y, covariance_xy, discount
      type(pde2d_coefficients_t) :: c
      allocate (c%variance_x(nx, ny), c%drift_x(nx, ny), c%variance_y(nx, ny), c%drift_y(nx, ny), &
                c%covariance_xy(nx, ny), c%discount(nx, ny))
      c%variance_x = variance_x; c%drift_x = drift_x
      c%variance_y = variance_y; c%drift_y = drift_y
      c%covariance_xy = covariance_xy; c%discount = discount
      call finalize_coefficients_2d(c)
   end function pde2d_constant_coefficients

   subroutine static2d_evaluate(self, time, grid, coefficients)
      class(static_provider_2d_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(tensor_grid2d_t), intent(in) :: grid
      type(pde2d_coefficients_t), intent(out) :: coefficients
      if (.not. is_finite(time)) error stop 'evaluation time must be finite'
      if (size(self%coefficients%variance_x, 1) /= grid%nx() .or. size(self%coefficients%variance_x, 2) /= grid%ny()) &
         error stop 'coefficient shape does not match grid shape'
      coefficients = self%coefficients
   end subroutine static2d_evaluate

   ! ---------------------------------------------------------------- split operator

   !> centred second-order first-derivative bands on a nonuniform grid (zero end rows)
   subroutine first_derivative_bands(g, l, d, u)
      type(grid1d_t), intent(in) :: g
      real(dp), allocatable, intent(out) :: l(:), d(:), u(:)
      integer :: n, i
      real(dp) :: hl, hr, hs
      n = g%size()
      allocate (l(n - 1), d(n), u(n - 1))
      l = 0.0_dp; d = 0.0_dp; u = 0.0_dp
      do i = 2, n - 1
         hl = g%nodes(i) - g%nodes(i - 1)
         hr = g%nodes(i + 1) - g%nodes(i)
         hs = hl + hr
         l(i - 1) = -hr/(hl*hs)
         d(i) = (hr - hl)/(hl*hr)
         u(i) = hl/(hr*hs)
      end do
   end subroutine first_derivative_bands

   !> build the directional line operators and the mixed-derivative stencil
   function build_split_operator2d(grid, coefficients, boundaries, drift_discretization, monotonicity_tolerance) &
      result(op)
      type(tensor_grid2d_t), intent(in) :: grid
      type(pde2d_coefficients_t), intent(in) :: coefficients
      type(boundary_set_2d_t), intent(in) :: boundaries
      integer, intent(in), optional :: drift_discretization
      real(dp), intent(in), optional :: monotonicity_tolerance
      type(split_operator2d_t) :: op
      type(operator1d_t) :: line
      type(pde1d_coefficients_t) :: c1
      integer :: nx, ny, i, j, dd
      real(dp) :: tol
      nx = grid%nx(); ny = grid%ny()
      if (size(coefficients%variance_x, 1) /= nx .or. size(coefficients%variance_x, 2) /= ny) &
         error stop 'coefficient shape does not match grid shape'
      dd = DRIFT_CENTERED_WITH_FALLBACK
      if (present(drift_discretization)) dd = drift_discretization
      tol = -1.0_dp
      if (present(monotonicity_tolerance)) tol = monotonicity_tolerance
      op%grid = grid
      op%coefficients = coefficients
      op%boundaries%x = pair_on_grid(boundaries%x, grid%x)
      op%boundaries%y = pair_on_grid(boundaries%y, grid%y)
      call alloc_batch(op%batches(1, PDE_BACKWARD), nx, ny, op%boundaries%x)
      call alloc_batch(op%batches(1, PDE_FORWARD), nx, ny, op%boundaries%x)
      call alloc_batch(op%batches(2, PDE_BACKWARD), ny, nx, op%boundaries%y)
      call alloc_batch(op%batches(2, PDE_FORWARD), ny, nx, op%boundaries%y)
      do j = 1, ny
         c1%variance = coefficients%variance_x(:, j)
         c1%drift = coefficients%drift_x(:, j)
         c1%discount = 0.5_dp*coefficients%discount(:, j)
         line = build_operator1d(grid%x, c1, op%boundaries%x, dd, tol)
         call store(op%batches(1, PDE_BACKWARD), j, line, PDE_BACKWARD)
         call store(op%batches(1, PDE_FORWARD), j, line, PDE_FORWARD)
         op%one_sided_x_nodes = op%one_sided_x_nodes + line%one_sided_nodes()
      end do
      do i = 1, nx
         c1%variance = coefficients%variance_y(i, :)
         c1%drift = coefficients%drift_y(i, :)
         c1%discount = 0.5_dp*coefficients%discount(i, :)
         line = build_operator1d(grid%y, c1, op%boundaries%y, dd, tol)
         call store(op%batches(2, PDE_BACKWARD), i, line, PDE_BACKWARD)
         call store(op%batches(2, PDE_FORWARD), i, line, PDE_FORWARD)
         op%one_sided_y_nodes = op%one_sided_y_nodes + line%one_sided_nodes()
      end do
      call first_derivative_bands(grid%x, op%dx_l, op%dx_d, op%dx_u)
      call first_derivative_bands(grid%y, op%dy_l, op%dy_d, op%dy_u)
      op%has_mixed = any(coefficients%covariance_xy /= 0.0_dp)
   contains
      subroutine alloc_batch(b, n, m, bounds)
         type(line_batch_t), intent(out) :: b
         integer, intent(in) :: n, m
         type(boundary_pair_t), intent(in) :: bounds
         allocate (b%lower(n - 1, m), b%diagonal(n, m), b%upper(n - 1, m))
         b%boundaries = bounds
         b%first = 1
         if (bounds%left%kind /= BC_NATURAL) b%first = 2
         b%last = n
         if (bounds%right%kind /= BC_NATURAL) b%last = n - 1
      end subroutine alloc_batch
      subroutine store(b, k, l, direction)
         type(line_batch_t), intent(inout) :: b
         integer, intent(in) :: k, direction
         type(operator1d_t), intent(in) :: l
         if (direction == PDE_BACKWARD) then
            b%lower(:, k) = l%backward%lower; b%diagonal(:, k) = l%backward%diagonal; b%upper(:, k) = l%backward%upper
         else
            b%lower(:, k) = l%forward%lower; b%diagonal(:, k) = l%forward%diagonal; b%upper(:, k) = l%forward%upper
         end if
      end subroutine store
   end function build_split_operator2d

   !> apply the bands of every line: values(node, line)
   pure function batch_apply(b, values) result(r)
      type(line_batch_t), intent(in) :: b
      real(dp), intent(in) :: values(:, :)
      real(dp) :: r(size(values, 1), size(values, 2))
      integer :: n
      n = size(values, 1)
      r = b%diagonal*values
      r(:n - 1, :) = r(:n - 1, :) + b%upper*values(2:, :)
      r(2:, :) = r(2:, :) + b%lower*values(:n - 1, :)
   end function batch_apply

   !> tridiagonal bands applied along the first axis of a matrix
   pure function bands_apply(l, d, u, values) result(r)
      real(dp), intent(in) :: l(:), d(:), u(:), values(:, :)
      real(dp) :: r(size(values, 1), size(values, 2))
      integer :: n, j
      n = size(values, 1)
      do j = 1, size(values, 2)
         r(:, j) = d*values(:, j)
         r(:n - 1, j) = r(:n - 1, j) + u*values(2:, j)
         r(2:, j) = r(2:, j) + l*values(:n - 1, j)
      end do
   end function bands_apply

   !> mixed component c u_xy (backward) or its weighted adjoint (forward)
   function so_apply_a0(self, values, direction) result(r)
      class(split_operator2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp), allocatable :: tmp(:, :)
      if (.not. self%has_mixed) then
         r = 0.0_dp
         return
      end if
      if (direction == PDE_BACKWARD) then
         tmp = bands_apply(self%dx_l, self%dx_d, self%dx_u, values)
         tmp = transpose(bands_apply(self%dy_l, self%dy_d, self%dy_u, transpose(tmp)))
         r = self%coefficients%covariance_xy*tmp
      else
         tmp = self%grid%weights*self%coefficients%covariance_xy*values
         tmp = bands_apply(self%dx_u, self%dx_d, self%dx_l, tmp)
         tmp = transpose(bands_apply(self%dy_u, self%dy_d, self%dy_l, transpose(tmp)))
         r = tmp/self%grid%weights
      end if
   end function so_apply_a0

   function so_apply_a1(self, values, direction) result(r)
      class(split_operator2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      r = batch_apply(self%batches(1, direction), values)
   end function so_apply_a1

   function so_apply_a2(self, values, direction) result(r)
      class(split_operator2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      r = transpose(batch_apply(self%batches(2, direction), transpose(values)))
   end function so_apply_a2

   function so_apply_full(self, values, direction) result(r)
      class(split_operator2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      r = self%apply_a0(values, direction) + self%apply_a1(values, direction) + self%apply_a2(values, direction)
   end function so_apply_full

   !> factor every line of I - scale*A, with the per-line near-zero pivot test
   subroutine batch_factor(b, scale)
      type(line_batch_t), intent(inout) :: b
      real(dp), intent(in) :: scale
      real(dp), allocatable :: piv(:, :), lo(:, :), up(:, :), mag(:), tol(:)
      real(dp) :: dummy
      integer :: n, m, k, i, j
      n = size(b%diagonal, 1); m = size(b%diagonal, 2)
      if (n < 4 .and. (b%boundaries%left%kind == BC_LINEAR_EXTRAPOLATION .or. &
                       b%boundaries%right%kind == BC_LINEAR_EXTRAPOLATION)) &
         error stop 'linear-extrapolation boundaries require at least four grid nodes'
      piv = 1.0_dp - scale*b%diagonal(b%first:b%last, :)
      lo = -scale*b%lower(b%first:b%last - 1, :)
      up = -scale*b%upper(b%first:b%last - 1, :)
      k = size(piv, 1)
      b%cache%has_left = b%first > 1
      b%cache%has_right = b%last < n
      if (allocated(b%cache%left_shift)) deallocate (b%cache%left_shift)
      if (allocated(b%cache%right_shift)) deallocate (b%cache%right_shift)
      allocate (b%cache%left_shift(m), b%cache%right_shift(m))
      b%cache%left_shift = 0.0_dp; b%cache%right_shift = 0.0_dp
      do j = 1, m
         dummy = 0.0_dp
         if (b%cache%has_left) then
            if (k > 1) then
               b%cache%left_shift(j) = eliminate_endpoint(piv(1, j), up(1, j), -scale*b%lower(1, j), &
                                                          b%boundaries%left)
            else
               b%cache%left_shift(j) = eliminate_endpoint(piv(1, j), dummy, -scale*b%lower(1, j), b%boundaries%left)
            end if
         end if
         if (b%cache%has_right) then
            if (k > 1) then
               b%cache%right_shift(j) = eliminate_endpoint(piv(k, j), lo(k - 1, j), -scale*b%upper(n - 1, j), &
                                                           b%boundaries%right)
            else
               b%cache%right_shift(j) = eliminate_endpoint(piv(k, j), dummy, -scale*b%upper(n - 1, j), &
                                                           b%boundaries%right)
            end if
         end if
      end do
      if (.not. (all(is_finite(piv)) .and. all(is_finite(lo)) .and. all(is_finite(up)))) &
         error stop 'implicit matrix must contain only finite values'
      if (k == 1) then
         if (any(piv(1, :) == 0.0_dp)) error stop 'backward boundary system has a zero scalar pivot'
      else
         allocate (mag(m), tol(m))
         do j = 1, m
            mag(j) = max(1.0_dp, maxval(abs(piv(:, j))), maxval(abs(lo(:, j))), maxval(abs(up(:, j))))
         end do
         tol = 64.0_dp*epsilon(1.0_dp)*mag*real(k, dp)
         do i = 1, k
            if (any(abs(piv(i, :)) <= tol)) error stop 'near-zero pivot in tridiagonal batch'
            if (i < k) then
               lo(i, :) = lo(i, :)/piv(i, :)
               piv(i + 1, :) = piv(i + 1, :) - lo(i, :)*up(i, :)
            end if
         end do
      end if
      b%cache%scale = scale
      call move_alloc(lo, b%cache%multipliers)
      call move_alloc(piv, b%cache%pivots)
      call move_alloc(up, b%cache%upper)
   end subroutine batch_factor

   !> solve (I - theta h A) u = rhs for every line, reusing the factors of the last scale
   function batch_solve(b, rhs, step_size, theta) result(x)
      type(line_batch_t), intent(inout) :: b
      real(dp), intent(in) :: rhs(:, :), step_size, theta
      real(dp) :: x(size(rhs, 1), size(rhs, 2))
      real(dp), allocatable :: v(:, :)
      real(dp) :: scale
      integer :: k, i, j
      if (.not. is_finite(step_size) .or. step_size <= 0.0_dp) error stop 'step_size must be finite and positive'
      if (theta < 0.0_dp .or. theta > 1.0_dp) error stop 'theta must be finite and in [0, 1]'
      scale = theta*step_size
      if (b%cache%scale /= scale) call batch_factor(b, scale)
      v = rhs(b%first:b%last, :)
      k = size(v, 1)
      if (b%cache%has_left) v(1, :) = v(1, :) - b%cache%left_shift
      if (b%cache%has_right) v(k, :) = v(k, :) - b%cache%right_shift
      if (.not. all(is_finite(v))) error stop 'rhs must contain only finite values'
      do i = 2, k
         v(i, :) = v(i, :) - b%cache%multipliers(i - 1, :)*v(i - 1, :)
      end do
      v(k, :) = v(k, :)/b%cache%pivots(k, :)
      do i = k - 1, 1, -1
         v(i, :) = (v(i, :) - b%cache%upper(i, :)*v(i + 1, :))/b%cache%pivots(i, :)
      end do
      if (k == size(rhs, 1)) then
         x = v
         return
      end if
      x = 0.0_dp
      x(b%first:b%last, :) = v
      do j = 1, size(x, 2)
         x(:, j) = enforce_prescribed_boundaries(x(:, j), b%boundaries)
      end do
   end function batch_solve

   subroutine check_forward_boundaries(self, direction)
      type(split_operator2d_t), intent(in) :: self
      integer, intent(in) :: direction
      if (direction == PDE_FORWARD .and. (self%boundaries%x%left%kind /= BC_NATURAL .or. &
                                          self%boundaries%x%right%kind /= BC_NATURAL .or. &
                                          self%boundaries%y%left%kind /= BC_NATURAL .or. &
                                          self%boundaries%y%right%kind /= BC_NATURAL)) &
         error stop 'forward line solves require natural boundaries'
   end subroutine check_forward_boundaries

   !> (I - theta h A1) u = rhs line by line
   function so_solve_a1(self, rhs, direction, step_size, theta) result(x)
      class(split_operator2d_t), intent(inout) :: self
      real(dp), intent(in) :: rhs(:, :), step_size, theta
      integer, intent(in) :: direction
      real(dp) :: x(size(rhs, 1), size(rhs, 2))
      call check_forward_boundaries(self, direction)
      x = batch_solve(self%batches(1, direction), rhs, step_size, theta)
   end function so_solve_a1

   !> (I - theta h A2) u = rhs line by line
   function so_solve_a2(self, rhs, direction, step_size, theta) result(x)
      class(split_operator2d_t), intent(inout) :: self
      real(dp), intent(in) :: rhs(:, :), step_size, theta
      integer, intent(in) :: direction
      real(dp) :: x(size(rhs, 1), size(rhs, 2))
      call check_forward_boundaries(self, direction)
      x = transpose(batch_solve(self%batches(2, direction), transpose(rhs), step_size, theta))
   end function so_solve_a2

   ! ---------------------------------------------------------------- ADI steps

   subroutine backward_douglas_sweep(op, state, h, th, predictor, stage_y, a0, a1, a2)
      type(split_operator2d_t), intent(inout) :: op
      real(dp), intent(in) :: state(:, :), h, th
      real(dp), allocatable, intent(out) :: predictor(:, :), stage_y(:, :), a0(:, :), a1(:, :), a2(:, :)
      real(dp), allocatable :: stage_x(:, :)
      a0 = op%apply_a0(state, PDE_BACKWARD)
      a1 = op%apply_a1(state, PDE_BACKWARD)
      a2 = op%apply_a2(state, PDE_BACKWARD)
      predictor = state + h*(a0 + a1 + a2)
      stage_x = op%solve_a1(predictor - th*h*a1, PDE_BACKWARD, h, th)
      stage_y = op%solve_a2(stage_x - th*h*a2, PDE_BACKWARD, h, th)
   end subroutine backward_douglas_sweep

   !> one frozen-coefficient step of the configured scheme
   function adi_step(op, values, direction, step_size, config) result(r)
      type(split_operator2d_t), intent(inout) :: op
      real(dp), intent(in) :: values(:, :), step_size
      integer, intent(in) :: direction
      type(adi_config_t), intent(in) :: config
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp) :: h, th
      h = step_size
      th = config%theta
      if (.not. is_finite(h) .or. h <= 0.0_dp) error stop 'step_size must be finite and positive'
      if (.not. (th > 0.0_dp .and. th <= 1.0_dp)) error stop 'ADI theta must be finite and in (0, 1]'
      select case (config%scheme)
      case (ADI_DOUGLAS)
         r = douglas_step(op, values, direction, h, th)
      case (ADI_CRAIG_SNEYD)
         r = craig_sneyd_step(op, values, direction, h, th)
      case (ADI_HUNDSDORFER_VERWER)
         r = hundsdorfer_verwer_step(op, values, direction, h, th)
      case default
         error stop 'unsupported ADI scheme'
      end select
   end function adi_step

   function douglas_step(op, state, direction, h, th) result(r)
      type(split_operator2d_t), intent(inout) :: op
      real(dp), intent(in) :: state(:, :), h, th
      integer, intent(in) :: direction
      real(dp) :: r(size(state, 1), size(state, 2))
      real(dp), allocatable :: predictor(:, :), stage_y(:, :), a0(:, :), a1(:, :), a2(:, :), stage_x(:, :)
      if (direction == PDE_BACKWARD) then
         call backward_douglas_sweep(op, state, h, th, predictor, stage_y, a0, a1, a2)
         r = stage_y
         return
      end if
      stage_y = op%solve_a2(state, direction, h, th)
      stage_x = op%solve_a1(stage_y, direction, h, th)
      r = stage_x + h*op%apply_full(stage_x, direction) - th*h*op%apply_a1(stage_x, direction) &
          - th*h*op%apply_a2(stage_y, direction)
   end function douglas_step

   function craig_sneyd_step(op, state, direction, h, th) result(r)
      type(split_operator2d_t), intent(inout) :: op
      real(dp), intent(in) :: state(:, :), h, th
      integer, intent(in) :: direction
      real(dp) :: r(size(state, 1), size(state, 2))
      real(dp), allocatable :: predictor(:, :), first(:, :), a0(:, :), a1(:, :), a2(:, :), corrected(:, :), &
                               stage_x(:, :)
      real(dp), allocatable :: y2(:, :), x2(:, :), pbar(:, :), a1bar(:, :), a2bar(:, :), delta(:, :), &
                               fbar(:, :), sbar(:, :), y1(:, :), x1(:, :), a0bar(:, :)
      if (direction == PDE_BACKWARD) then
         call backward_douglas_sweep(op, state, h, th, predictor, first, a0, a1, a2)
         corrected = predictor + 0.5_dp*h*op%apply_a0(first - state, PDE_BACKWARD)
         stage_x = op%solve_a1(corrected - th*h*a1, PDE_BACKWARD, h, th)
         r = op%solve_a2(stage_x - th*h*a2, PDE_BACKWARD, h, th)
         return
      end if
      ! reverse accumulation of the backward computation graph
      y2 = op%solve_a2(state, PDE_FORWARD, h, th)
      x2 = op%solve_a1(y2, PDE_FORWARD, h, th)
      pbar = x2
      a1bar = -th*h*x2
      a2bar = -th*h*y2
      delta = 0.5_dp*h*op%apply_a0(x2, PDE_FORWARD)
      fbar = delta
      sbar = -delta
      y1 = op%solve_a2(fbar, PDE_FORWARD, h, th)
      x1 = op%solve_a1(y1, PDE_FORWARD, h, th)
      pbar = pbar + x1
      a1bar = a1bar - th*h*x1
      a2bar = a2bar - th*h*y1
      sbar = sbar + pbar
      a0bar = h*pbar
      a1bar = a1bar + h*pbar
      a2bar = a2bar + h*pbar
      sbar = sbar + op%apply_a0(a0bar, PDE_FORWARD)
      sbar = sbar + op%apply_a1(a1bar, PDE_FORWARD)
      sbar = sbar + op%apply_a2(a2bar, PDE_FORWARD)
      r = sbar
   end function craig_sneyd_step

   function hundsdorfer_verwer_step(op, state, direction, h, th) result(r)
      type(split_operator2d_t), intent(inout) :: op
      real(dp), intent(in) :: state(:, :), h, th
      integer, intent(in) :: direction
      real(dp) :: r(size(state, 1), size(state, 2))
      real(dp), allocatable :: predictor(:, :), first(:, :), a0(:, :), a1(:, :), a2(:, :), corrected(:, :), &
                               stage_x(:, :), a1f(:, :), a2f(:, :)
      real(dp), allocatable :: y2(:, :), x2(:, :), pbar(:, :), a1bar(:, :), a2bar(:, :), delta(:, :), &
                               fbar(:, :), sbar(:, :), y1(:, :), x1(:, :), a0bar(:, :)
      if (direction == PDE_BACKWARD) then
         call backward_douglas_sweep(op, state, h, th, predictor, first, a0, a1, a2)
         corrected = predictor + 0.5_dp*h*op%apply_full(first - state, PDE_BACKWARD)
         a1f = op%apply_a1(first, PDE_BACKWARD)
         a2f = op%apply_a2(first, PDE_BACKWARD)
         stage_x = op%solve_a1(corrected - th*h*a1f, PDE_BACKWARD, h, th)
         r = op%solve_a2(stage_x - th*h*a2f, PDE_BACKWARD, h, th)
         return
      end if
      y2 = op%solve_a2(state, PDE_FORWARD, h, th)
      x2 = op%solve_a1(y2, PDE_FORWARD, h, th)
      pbar = x2
      fbar = -th*h*op%apply_a1(x2, PDE_FORWARD)
      fbar = fbar - th*h*op%apply_a2(y2, PDE_FORWARD)
      delta = 0.5_dp*h*op%apply_full(x2, PDE_FORWARD)
      fbar = fbar + delta
      sbar = -delta
      y1 = op%solve_a2(fbar, PDE_FORWARD, h, th)
      x1 = op%solve_a1(y1, PDE_FORWARD, h, th)
      pbar = pbar + x1
      a1bar = -th*h*x1
      a2bar = -th*h*y1
      sbar = sbar + pbar
      a0bar = h*pbar
      a1bar = a1bar + h*pbar
      a2bar = a2bar + h*pbar
      sbar = sbar + op%apply_a0(a0bar, PDE_FORWARD)
      sbar = sbar + op%apply_a1(a1bar, PDE_FORWARD)
      sbar = sbar + op%apply_a2(a2bar, PDE_FORWARD)
      r = sbar
   end function hundsdorfer_verwer_step

   ! ---------------------------------------------------------------- solver

   !> typed boundary values on every x line, then every y line
   function enforce_boundaries_2d(values, b) result(r)
      real(dp), intent(in) :: values(:, :)
      type(boundary_set_2d_t), intent(in) :: b
      real(dp) :: r(size(values, 1), size(values, 2))
      integer :: i, j
      r = values
      do j = 1, size(r, 2)
         r(:, j) = enforce_prescribed_boundaries(r(:, j), b%x)
      end do
      do i = 1, size(r, 1)
         r(i, :) = enforce_prescribed_boundaries(r(i, :), b%y)
      end do
   end function enforce_boundaries_2d

   function make_step_diagnostics_2d(step_index, time_start, time_end, coef_time, direction, grid, op, b, values, &
                                     raw_values, expected_mass, renormalized, policy) result(d)
      integer, intent(in) :: step_index, direction
      real(dp), intent(in) :: time_start, time_end, coef_time, expected_mass
      type(tensor_grid2d_t), intent(in) :: grid
      type(split_operator2d_t), intent(in) :: op
      type(boundary_set_2d_t), intent(in) :: b
      real(dp), intent(in) :: values(:, :), raw_values(:, :)
      logical, intent(in) :: renormalized
      type(density_policy_t), intent(in) :: policy
      type(pde_diagnostics_2d_t) :: d
      real(dp), allocatable :: rate(:, :), xm(:, :), ym(:, :), cx(:, :), cy(:, :)
      real(dp) :: l, r
      integer :: nx, ny, i, j
      nx = size(values, 1); ny = size(values, 2)
      d%step_index = step_index
      d%time_start = time_start
      d%time_end = time_end
      d%coefficient_time = coef_time
      d%direction = direction
      d%raw_mass = nan(); d%mass = nan(); d%expected_mass = nan(); d%mass_error = nan(); d%negative_mass = nan()
      d%mean_x = nan(); d%mean_y = nan(); d%variance_x = nan(); d%variance_y = nan(); d%covariance_xy = nan()
      d%x_left_boundary_rate = nan(); d%x_right_boundary_rate = nan()
      d%y_left_boundary_rate = nan(); d%y_right_boundary_rate = nan()
      if (direction == PDE_FORWARD) then
         d%raw_mass = grid%integrate(raw_values)
         d%mass = grid%integrate(values)
         d%expected_mass = expected_mass
         d%mass_error = d%raw_mass - expected_mass
         d%negative_mass = -grid%integrate(min(raw_values, 0.0_dp))
         if (abs(d%mass) > tiny(1.0_dp)) then
            xm = grid%x_mesh(); ym = grid%y_mesh()
            d%mean_x = grid%integrate(xm*values)/d%mass
            d%mean_y = grid%integrate(ym*values)/d%mass
            cx = xm - d%mean_x
            cy = ym - d%mean_y
            d%variance_x = grid%integrate(cx**2*values)/d%mass
            d%variance_y = grid%integrate(cy**2*values)/d%mass
            d%covariance_xy = grid%integrate(cx*cy*values)/d%mass
         end if
         rate = op%apply_full(raw_values, PDE_FORWARD)
         d%x_left_boundary_rate = sum(grid%weights(1, :)*rate(1, :))
         d%x_right_boundary_rate = sum(grid%weights(nx, :)*rate(nx, :))
         d%y_left_boundary_rate = sum(grid%weights(:, 1)*rate(:, 1))
         d%y_right_boundary_rate = sum(grid%weights(:, ny)*rate(:, ny))
         d%negative_tolerance_exceeded = d%negative_mass > policy%negativity_tolerance
         d%mass_tolerance_exceeded = abs(d%mass_error) > policy%mass_error_tolerance
      end if
      do j = 1, ny
         call boundary_residuals(values(:, j), b%x, l, r)
         d%x_left_boundary_residual = max(d%x_left_boundary_residual, abs(l))
         d%x_right_boundary_residual = max(d%x_right_boundary_residual, abs(r))
      end do
      do i = 1, nx
         call boundary_residuals(values(i, :), b%y, l, r)
         d%y_left_boundary_residual = max(d%y_left_boundary_residual, abs(l))
         d%y_right_boundary_residual = max(d%y_right_boundary_residual, abs(r))
      end do
      d%minimum_value = minval(values)
      d%maximum_value = maxval(values)
      d%one_sided_x_nodes = op%one_sided_x_nodes
      d%one_sided_y_nodes = op%one_sided_y_nodes
      d%minimum_covariance_psd_margin = minval(op%coefficients%covariance_psd_margin)
      d%minimum_discount = minval(op%coefficients%discount)
      d%maximum_discount = maxval(op%coefficients%discount)
      d%renormalized = renormalized
      d%jump_clamped_mass = nan(); d%jump_killed_mass = nan(); d%jump_truncated_probability = nan()
   end function make_step_diagnostics_2d

   !> propagate an initial density forward or a terminal value backward over time_grid.
   !> jump: exponential marks in either direction; forward_x_jump: a forward fixed-size x jump
   !> (supply the continuous coefficients including any drift compensation).
   function solver2d_solve(self, grid, provider, boundaries, direction, time_grid, values, save_times, jump, &
                           forward_x_jump) result(sol)
      class(pde2d_adi_solver_t), intent(in) :: self
      type(tensor_grid2d_t), intent(in) :: grid
      class(coefficient_provider_2d_t), intent(in) :: provider
      type(boundary_set_2d_t), intent(in) :: boundaries
      integer, intent(in) :: direction
      real(dp), intent(in) :: time_grid(:), values(:, :)
      real(dp), intent(in), optional :: save_times(:)
      type(exponential_jump_process_t), intent(in), optional :: jump
      type(fixed_x_jump_t), intent(in), optional :: forward_x_jump
      type(pde_solution_2d_t) :: sol
      type(boundary_set_2d_t) :: b
      type(exponential_jump_step_t) :: first, second
      type(forward_translation_t) :: half_jump
      logical :: translate, split_discount
      real(dp), allocatable :: dinput(:, :), mass_input(:, :)
      real(dp) :: killed, tail, clamped, discount_loss
      type(split_operator2d_t) :: op
      type(pde2d_coefficients_t) :: coefficients
      real(dp), allocatable :: times(:), state(:, :), raw(:, :), saved(:, :, :), saved_t(:), unit(:, :)
      logical, allocatable :: save_idx(:)
      logical :: have_op, renormalized
      integer :: nx, ny, n_steps, step, interval, arrival, n_saved
      real(dp) :: t0, t1, h, ct, expected, raw_mass
      if (direction == PDE_FORWARD .and. (boundaries%x%left%kind /= BC_NATURAL .or. &
                                          boundaries%x%right%kind /= BC_NATURAL .or. &
                                          boundaries%y%left%kind /= BC_NATURAL .or. &
                                          boundaries%y%right%kind /= BC_NATURAL)) &
         error stop 'forward propagation currently requires natural boundaries derived by adjoint'
      nx = grid%nx(); ny = grid%ny()
      if (present(jump)) then
         call jump%validate_grid_2d(grid)
         if (present(forward_x_jump)) error stop 'supply only one of jump and forward_x_jump'
      end if
      translate = .false.
      if (present(forward_x_jump)) then
         if (direction /= PDE_FORWARD) error stop 'forward_x_jump requires forward density propagation'
         if (.not. is_finite(forward_x_jump%intensity) .or. forward_x_jump%intensity < 0.0_dp .or. &
             .not. is_finite(forward_x_jump%jump_size)) &
            error stop 'fixed x jumps require a finite nonnegative rate and finite size'
         translate = forward_x_jump%intensity > 0.0_dp .and. forward_x_jump%jump_size /= 0.0_dp
      end if
      if (size(values, 1) /= nx .or. size(values, 2) /= ny) error stop 'values do not match the grid shape'
      if (.not. all(is_finite(values))) error stop 'values must contain only finite values'
      b%x = pair_on_grid(boundaries%x, grid%x)
      b%y = pair_on_grid(boundaries%y, grid%y)
      times = validated_time_grid(time_grid)
      state = values
      if (direction == PDE_BACKWARD) state = enforce_boundaries_2d(state, b)
      allocate (save_idx(size(times)))
      save_idx = .false.
      if (present(save_times)) save_idx = resolve_save_indices(times, save_times)
      allocate (saved(nx, ny, count(save_idx)), saved_t(count(save_idx)))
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
            if (.not. allocated(coefficients%covariance_psd_margin)) call finalize_coefficients_2d(coefficients)
            op = build_split_operator2d(grid, coefficients, b, self%config%drift_discretization, &
                                        self%config%monotonicity_tolerance)
            have_op = .true.
         end if
         dinput = state
         if (translate) then
            if (half_jump%dt /= 0.5_dp*h) half_jump = build_forward_translation(grid%x, forward_x_jump%intensity, &
                                                                               forward_x_jump%jump_size, 0.5_dp*h)
            dinput = half_jump%apply(state)
         end if
         if (present(jump)) then
            first = jump%poisson_step(state, direction, 0.5_dp*h)
            dinput = first%values
            if (direction == PDE_BACKWARD) dinput = enforce_boundaries_2d(dinput, b)
         end if
         raw = adi_step(op, dinput, direction, h, self%config)
         killed = nan(); tail = nan(); clamped = nan()
         if (present(jump)) then
            second = jump%poisson_step(raw, direction, 0.5_dp*h)
            raw = second%values
            tail = first%truncated_probability*(2.0_dp - first%truncated_probability)
            if (direction == PDE_FORWARD) killed = first%killed_mass + second%killed_mass
         end if
         if (translate) then
            clamped = half_jump%clamped_mass(state, grid%y) + half_jump%clamped_mass(raw, grid%y)
            raw = half_jump%apply(raw)
         end if
         renormalized = .false.
         expected = nan()
         if (direction == PDE_FORWARD) then
            split_discount = (translate .or. present(jump)) .and. any(op%coefficients%discount /= 0.0_dp)
            mass_input = state
            if (split_discount) mass_input = dinput
            if (any(op%coefficients%discount /= 0.0_dp)) then
               allocate (unit(nx, ny))
               unit = 1.0_dp
               expected = grid%integrate(mass_input*adi_step(op, unit, PDE_BACKWARD, h, self%config))
               deallocate (unit)
            else
               expected = grid%integrate(mass_input)
            end if
            if (present(jump)) then
               if (split_discount) then
                  discount_loss = grid%integrate(dinput) - expected
                  expected = grid%integrate(state) - discount_loss
               end if
               expected = expected - killed
            end if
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
            raw = enforce_boundaries_2d(raw, b)
            state = raw
         end if
         sol%diagnostics(step) = make_step_diagnostics_2d(step - 1, t0, t1, ct, direction, grid, op, b, state, raw, &
                                                          expected, renormalized, self%density_policy)
         sol%diagnostics(step)%jump_clamped_mass = clamped
         sol%diagnostics(step)%jump_killed_mass = killed
         sol%diagnostics(step)%jump_truncated_probability = tail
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
         saved(:, :, n_saved) = state
         saved_t(n_saved) = t
      end subroutine push
   end function solver2d_solve

end module svm_pde_2d
