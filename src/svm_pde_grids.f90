!> Immutable one- and two-dimensional grids for the finite-difference PDE solvers:
!> nonuniform nodes with trapezoidal (cell-edge) quadrature weights. Interpolation, delta
!> projection, integration and marginals share the same weights, so forward/backward
!> adjoint identities hold in one discrete measure.
!>
!> Translates stochvolmodels/pde_solvers/grids.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_grids
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: linspace, searchsorted_left
   implicit none
   private

   !> propagation direction in calendar time: forward densities, backward values
   integer, parameter, public :: PDE_FORWARD = 1, PDE_BACKWARD = 2

   !> signed quadrature mass at each endpoint of a 1-D density
   type, public :: boundary_mass_1d_t
      real(dp) :: x_lower = 0.0_dp, x_upper = 0.0_dp
   contains
      procedure :: signed_total => bm1_signed
      procedure :: absolute_total => bm1_absolute
   end type boundary_mass_1d_t

   !> signed mass on each full edge (corners included); totals count perimeter nodes once
   type, public :: boundary_mass_2d_t
      real(dp) :: x_lower = 0.0_dp, x_upper = 0.0_dp, y_lower = 0.0_dp, y_upper = 0.0_dp
      real(dp) :: signed_total = 0.0_dp, absolute_total = 0.0_dp
   end type boundary_mass_2d_t

   !> strictly increasing nodes with trapezoidal quadrature weights
   type, public :: grid1d_t
      real(dp), allocatable :: nodes(:), cell_edges(:), weights(:), spacings(:)
   contains
      procedure :: size => g1_size
      procedure :: integrate => g1_integrate
      procedure :: boundary_mass => g1_boundary_mass
      procedure :: locate => g1_locate
      procedure :: project_delta => g1_project_delta
   end type grid1d_t

   !> tensor product of two 1-D grids, arrays of shape (nx, ny)
   type, public :: tensor_grid2d_t
      type(grid1d_t) :: x, y
      real(dp), allocatable :: weights(:, :)
   contains
      procedure :: nx => g2_nx
      procedure :: ny => g2_ny
      procedure :: integrate => g2_integrate
      procedure :: boundary_mass => g2_boundary_mass
      procedure :: marginalize_x => g2_marginalize_x
      procedure :: marginalize_y => g2_marginalize_y
      procedure :: project_delta => g2_project_delta
      procedure :: x_mesh => g2_x_mesh
      procedure :: y_mesh => g2_y_mesh
   end type tensor_grid2d_t

   public :: new_grid1d, grid1d_uniform, grid1d_concentrated, new_tensor_grid2d

contains

   pure real(dp) function bm1_signed(self)
      class(boundary_mass_1d_t), intent(in) :: self
      bm1_signed = self%x_lower + self%x_upper
   end function bm1_signed

   pure real(dp) function bm1_absolute(self)
      class(boundary_mass_1d_t), intent(in) :: self
      bm1_absolute = abs(self%x_lower) + abs(self%x_upper)
   end function bm1_absolute

   !> validated grid on the given nodes (Grid1D)
   function new_grid1d(nodes) result(g)
      real(dp), intent(in) :: nodes(:)
      type(grid1d_t) :: g
      integer :: n
      n = size(nodes)
      if (n < 3) error stop 'grid nodes must contain at least three points'
      if (.not. all(is_finite(nodes))) error stop 'grid nodes must contain only finite values'
      g%nodes = nodes
      g%spacings = nodes(2:) - nodes(:n - 1)
      if (any(g%spacings <= 0.0_dp)) error stop 'grid nodes must be strictly increasing'
      allocate (g%cell_edges(n + 1))
      g%cell_edges(1) = nodes(1)
      g%cell_edges(n + 1) = nodes(n)
      g%cell_edges(2:n) = 0.5_dp*(nodes(:n - 1) + nodes(2:))
      g%weights = g%cell_edges(2:) - g%cell_edges(:n)
   end function new_grid1d

   subroutine check_bounds(lower, upper, n)
      real(dp), intent(in) :: lower, upper
      integer, intent(in) :: n
      if (n < 3) error stop 'grid size must be an integer of at least three'
      if (.not. (is_finite(lower) .and. is_finite(upper))) error stop 'grid bounds must be finite'
      if (lower >= upper) error stop 'grid lower bound must be strictly smaller than upper'
   end subroutine check_bounds

   !> uniform grid including both endpoints
   function grid1d_uniform(lower, upper, n) result(g)
      real(dp), intent(in) :: lower, upper
      integer, intent(in) :: n
      type(grid1d_t) :: g
      call check_bounds(lower, upper, n)
      g = new_grid1d(linspace(lower, upper, n))
   end function grid1d_uniform

   !> sinh grid concentrated around an interior center with the given scale
   function grid1d_concentrated(lower, upper, n, center, scale) result(g)
      real(dp), intent(in) :: lower, upper, center, scale
      integer, intent(in) :: n
      type(grid1d_t) :: g
      real(dp) :: t(n)
      call check_bounds(lower, upper, n)
      if (.not. is_finite(center) .or. .not. (lower < center .and. center < upper)) &
         error stop 'center must be finite and strictly inside the grid bounds'
      if (.not. is_finite(scale) .or. scale <= 0.0_dp) error stop 'scale must be finite and positive'
      t = linspace(asinh((lower - center)/scale), asinh((upper - center)/scale), n)
      t = center + scale*sinh(t)
      t(1) = lower
      t(n) = upper
      g = new_grid1d(t)
   end function grid1d_concentrated

   pure integer function g1_size(self)
      class(grid1d_t), intent(in) :: self
      g1_size = size(self%nodes)
   end function g1_size

   !> quadrature of nodal values
   pure real(dp) function g1_integrate(self, values)
      class(grid1d_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      g1_integrate = dot_product(self%weights, values)
   end function g1_integrate

   function g1_boundary_mass(self, density) result(m)
      class(grid1d_t), intent(in) :: self
      real(dp), intent(in) :: density(:)
      type(boundary_mass_1d_t) :: m
      integer :: n
      n = size(self%nodes)
      m%x_lower = self%weights(1)*density(1)
      m%x_upper = self%weights(n)*density(n)
   end function g1_boundary_mass

   !> bracketing nodes and linear interpolation weights of a point inside the grid
   subroutine g1_locate(self, point, left, right, weight_left, weight_right)
      class(grid1d_t), intent(in) :: self
      real(dp), intent(in) :: point
      integer, intent(out) :: left, right
      real(dp), intent(out) :: weight_left, weight_right
      integer :: n
      n = size(self%nodes)
      if (.not. is_finite(point) .or. point < self%nodes(1) .or. point > self%nodes(n)) &
         error stop 'point must be finite and inside the grid'
      right = searchsorted_left(self%nodes, point)
      if (right <= n) then
         if (point == self%nodes(right)) then
            left = right
            weight_left = 1.0_dp
            weight_right = 0.0_dp
            return
         end if
      end if
      left = right - 1
      weight_right = (point - self%nodes(left))/(self%nodes(right) - self%nodes(left))
      weight_left = 1.0_dp - weight_right
   end subroutine g1_locate

   !> Dirac mass projected with exact weighted mass and first moment
   function g1_project_delta(self, point) result(density)
      class(grid1d_t), intent(in) :: self
      real(dp), intent(in) :: point
      real(dp) :: density(size(self%nodes))
      integer :: left, right
      real(dp) :: wl, wr
      call self%locate(point, left, right, wl, wr)
      density = 0.0_dp
      density(left) = wl/self%weights(left)
      if (right /= left) density(right) = wr/self%weights(right)
   end function g1_project_delta

   function new_tensor_grid2d(x, y) result(g)
      type(grid1d_t), intent(in) :: x, y
      type(tensor_grid2d_t) :: g
      integer :: j
      g%x = x
      g%y = y
      allocate (g%weights(size(x%nodes), size(y%nodes)))
      do j = 1, size(y%nodes)
         g%weights(:, j) = x%weights*y%weights(j)
      end do
   end function new_tensor_grid2d

   pure integer function g2_nx(self)
      class(tensor_grid2d_t), intent(in) :: self
      g2_nx = size(self%x%nodes)
   end function g2_nx

   pure integer function g2_ny(self)
      class(tensor_grid2d_t), intent(in) :: self
      g2_ny = size(self%y%nodes)
   end function g2_ny

   pure real(dp) function g2_integrate(self, values)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      g2_integrate = sum(self%weights*values)
   end function g2_integrate

   function g2_x_mesh(self) result(m)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp) :: m(size(self%x%nodes), size(self%y%nodes))
      integer :: j
      do j = 1, size(self%y%nodes)
         m(:, j) = self%x%nodes
      end do
   end function g2_x_mesh

   function g2_y_mesh(self) result(m)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp) :: m(size(self%x%nodes), size(self%y%nodes))
      integer :: i
      do i = 1, size(self%x%nodes)
         m(i, :) = self%y%nodes
      end do
   end function g2_y_mesh

   function g2_boundary_mass(self, density) result(m)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp), intent(in) :: density(:, :)
      type(boundary_mass_2d_t) :: m
      real(dp), allocatable :: left(:), right(:), lower(:), upper(:), perimeter(:)
      integer :: nx, ny
      nx = size(density, 1); ny = size(density, 2)
      left = density(1, :)*self%weights(1, :)
      right = density(nx, :)*self%weights(nx, :)
      lower = density(:, 1)*self%weights(:, 1)
      upper = density(:, ny)*self%weights(:, ny)
      perimeter = [left, right, lower(2:nx - 1), upper(2:nx - 1)]
      m%x_lower = sum(left); m%x_upper = sum(right)
      m%y_lower = sum(lower); m%y_upper = sum(upper)
      m%signed_total = sum(perimeter)
      m%absolute_total = sum(abs(perimeter))
   end function g2_boundary_mass

   !> integrate over x: values on the y grid
   function g2_marginalize_x(self, values) result(m)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      real(dp) :: m(size(values, 2))
      m = matmul(self%x%weights, values)
   end function g2_marginalize_x

   !> integrate over y: values on the x grid
   function g2_marginalize_y(self, values) result(m)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      real(dp) :: m(size(values, 1))
      m = matmul(values, self%y%weights)
   end function g2_marginalize_y

   function g2_project_delta(self, x0, y0) result(density)
      class(tensor_grid2d_t), intent(in) :: self
      real(dp), intent(in) :: x0, y0
      real(dp) :: density(size(self%x%nodes), size(self%y%nodes))
      real(dp) :: dx(size(self%x%nodes)), dy(size(self%y%nodes))
      integer :: j
      dx = self%x%project_delta(x0)
      dy = self%y%project_delta(y0)
      do j = 1, size(dy)
         density(:, j) = dx*dy(j)
      end do
   end function g2_project_delta

end module svm_pde_grids
