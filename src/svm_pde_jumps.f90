!> Jump operators for the PDE solvers:
!>
!> * translation_jump_t: a deterministic additive or level-multiplicative jump by linear
!>   interpolation (clamped at the grid ends) and its quadrature-weighted adjoint, with
!>   explicit and exact compound-Poisson steps (jumps.py);
!> * exponential_jump_kernel_t: the expectation over one exponential mark on an additive
!>   grid, by an exact linear-basis recurrence, and its weighted adjoint (exponential_jumps.py);
!> * exponential_jump_process_t: independent Poisson clocks with individual and common
!>   exponential marks on 1-D or tensor grids, with killed overshoot mass (compound_poisson.py);
!> * forward_translation_t: the forward Poisson translation of a fixed x jump on a tensor
!>   density, used by the 2-D solver (poisson.py).
!>
!> Poisson weights are truncated where the upper tail first falls below tail_tolerance and
!> renormalized, as in Python; the tail uses the regularized incomplete gamma function
!> (cephes igam/igamc, as scipy.special.pdtrc).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_jumps
   use svm_kinds, only: dp, nan, is_finite
   use svm_utils, only: searchsorted_left
   use svm_pde_grids, only: grid1d_t, tensor_grid2d_t, PDE_FORWARD, PDE_BACKWARD
   implicit none
   private

   integer, parameter, public :: JUMP_ADDITIVE = 1, JUMP_LEVEL_MULTIPLICATIVE = 2
   integer, parameter, public :: JUMP_TRANSLATION = 1, JUMP_EXPLICIT_EULER = 2, JUMP_COMPOUND_POISSON = 3
   integer, parameter, public :: JUMP_DOWN = 1, JUMP_UP = 2
   integer, parameter, public :: EXTERIOR_CLAMP = 1, EXTERIOR_ZERO = 2

   !> mass, moment, truncation and boundary effects of one jump operation (NaN when backward)
   type, public :: jump_step_diagnostics_t
      integer :: kind = JUMP_TRANSLATION, direction = PDE_FORWARD, poisson_terms = 1
      real(dp) :: step_size = 0.0_dp, intensity_step = 0.0_dp
      real(dp) :: retained_probability = 1.0_dp, truncated_probability = 0.0_dp
      real(dp) :: mass_before, mass_after, mass_change
      real(dp) :: first_moment_before, first_moment_after, first_moment_change
      real(dp) :: lower_boundary_mass_change, upper_boundary_mass_change, negative_mass
      real(dp) :: minimum_value = 0.0_dp, maximum_value = 0.0_dp
   end type jump_step_diagnostics_t

   type, public :: jump_step_result_t
      real(dp), allocatable :: values(:)
      type(jump_step_diagnostics_t) :: diagnostics
   end type jump_step_result_t

   !> deterministic jump of size jump_size at rate intensity
   type, public :: translation_jump_t
      type(grid1d_t) :: grid
      real(dp) :: intensity = 0.0_dp, jump_size = 0.0_dp
      integer :: coordinate = JUMP_ADDITIVE
      real(dp), allocatable :: target_nodes(:), left_weights(:), right_weights(:)
      integer, allocatable :: left_indices(:), right_indices(:)
   contains
      procedure :: translate => tj_translate
      procedure :: translation_step => tj_translation_step
      procedure :: apply_generator => tj_apply_generator
      procedure :: explicit_step => tj_explicit_step
      procedure :: poisson_step => tj_poisson_step
      procedure :: translate_tensor => tj_translate_tensor
      procedure :: apply_tensor_generator => tj_apply_tensor_generator
      procedure :: poisson_step_tensor => tj_poisson_step_tensor
   end type translation_jump_t

   !> expectation over one exponential mark of mean 1/rate in an additive coordinate
   type, public :: exponential_jump_kernel_t
      type(grid1d_t) :: grid
      real(dp) :: rate = 1.0_dp
      integer :: side = JUMP_DOWN, exterior = EXTERIOR_CLAMP
      real(dp), allocatable :: exterior_probability(:), decay(:), far(:), near(:)
   contains
      procedure :: apply_matrix => ek_apply_matrix
      procedure :: apply_vector => ek_apply_vector
      procedure :: exterior_mass => ek_exterior_mass
   end type exponential_jump_kernel_t

   type, public :: exponential_jump_step_t
      real(dp), allocatable :: values(:, :)   !< (nx, 1) on a 1-D grid
      integer :: poisson_terms = 0
      real(dp) :: truncated_probability = 0.0_dp
      real(dp) :: killed_mass   !< NaN for backward steps
   end type exponential_jump_step_t

   !> constant-rate independent Poisson clocks for x, y and common exponential marks; on a
   !> 1-D grid only the x clock exists and states are (n, 1) arrays
   type, public :: exponential_jump_process_t
      logical :: is_tensor = .false.
      type(grid1d_t) :: x_grid, y_grid
      type(exponential_jump_kernel_t) :: x_kernel, y_kernel
      logical :: has_x_kernel = .false., has_y_kernel = .false.
      real(dp) :: x_intensity = 0.0_dp, y_intensity = 0.0_dp, common_intensity = 0.0_dp
      real(dp) :: total_intensity = 0.0_dp, px = 0.0_dp, py = 0.0_dp, pc = 0.0_dp
      real(dp), allocatable :: exit_weights(:, :)
   contains
      procedure :: poisson_step => ep_poisson_step
      procedure :: validate_grid_1d => ep_validate_grid_1d
      procedure :: validate_grid_2d => ep_validate_grid_2d
   end type exponential_jump_process_t

   !> fixed additive x jump at a constant rate (the FixedXJump protocol)
   type, public :: fixed_x_jump_t
      real(dp) :: intensity = 0.0_dp, jump_size = 0.0_dp
   end type fixed_x_jump_t

   !> forward Poisson translation along x of a tensor density, as coordinate entries
   type, public :: forward_translation_t
      real(dp) :: dt = -1.0_dp
      integer, allocatable :: rows(:), cols(:)
      real(dp), allocatable :: entries(:), clamped_weights(:)
   contains
      procedure :: apply => ft_apply
      procedure :: clamped_mass => ft_clamped_mass
   end type forward_translation_t

   abstract interface
      !> diffusion map of a Strang split step
      function diffusion_step_iface(values, direction, step_size) result(r)
         import :: dp
         real(dp), intent(in) :: values(:), step_size
         integer, intent(in) :: direction
         real(dp) :: r(size(values))
      end function diffusion_step_iface
   end interface

   public :: new_translation_jump, new_exponential_jump_kernel, new_exponential_jump_process
   public :: apply_common_exponential_jump, log_forward_jump_compensator, strang_split_step
   public :: poisson_weights, pdtrc, poisson_pmf, poisson_isf, build_forward_translation, diffusion_step_iface
   public :: expm1_exact, igam

contains

   ! ---------------------------------------------------------------- Poisson law

   !> regularized lower incomplete gamma P(a, x) (cephes igam)
   real(dp) function igam(a, x) result(p)
      real(dp), intent(in) :: a, x
      real(dp) :: ax, r, c, ans
      if (x <= 0.0_dp) then
         p = 0.0_dp
         return
      end if
      if (x > 1.0_dp .and. x > a) then
         p = 1.0_dp - igamc(a, x)
         return
      end if
      ax = a*log(x) - x - log_gamma(a)
      if (ax < -709.78271289338397_dp) then
         p = 0.0_dp
         return
      end if
      ax = exp(ax)
      r = a; c = 1.0_dp; ans = 1.0_dp
      do
         r = r + 1.0_dp
         c = c*x/r
         ans = ans + c
         if (c/ans <= epsilon(1.0_dp)/2.0_dp) exit
      end do
      p = ans*ax/a
   end function igam

   !> regularized upper incomplete gamma Q(a, x) (cephes igamc)
   recursive real(dp) function igamc(a, x) result(q)
      real(dp), intent(in) :: a, x
      real(dp), parameter :: big = 4.503599627370496e15_dp, biginv = 2.22044604925031308085e-16_dp
      real(dp) :: ax, y, z, c, pkm2, qkm2, pkm1, qkm1, ans, yc, pk, qk, r, t
      if (x <= 0.0_dp) then
         q = 1.0_dp
         return
      end if
      if (x < 1.0_dp .or. x < a) then
         q = 1.0_dp - igam(a, x)
         return
      end if
      ax = a*log(x) - x - log_gamma(a)
      if (ax < -709.78271289338397_dp) then
         q = 0.0_dp
         return
      end if
      ax = exp(ax)
      y = 1.0_dp - a; z = x + y + 1.0_dp; c = 0.0_dp
      pkm2 = 1.0_dp; qkm2 = x; pkm1 = x + 1.0_dp; qkm1 = z*x
      ans = pkm1/qkm1
      do
         c = c + 1.0_dp
         y = y + 1.0_dp
         z = z + 2.0_dp
         yc = y*c
         pk = pkm1*z - pkm2*yc
         qk = qkm1*z - qkm2*yc
         if (qk /= 0.0_dp) then
            r = pk/qk
            t = abs((ans - r)/r)
            ans = r
         else
            t = 1.0_dp
         end if
         pkm2 = pkm1; pkm1 = pk; qkm2 = qkm1; qkm1 = qk
         if (abs(pk) > big) then
            pkm2 = pkm2*biginv; pkm1 = pkm1*biginv; qkm2 = qkm2*biginv; qkm1 = qkm1*biginv
         end if
         if (t <= epsilon(1.0_dp)/2.0_dp) exit
      end do
      q = ans*ax
   end function igamc

   !> P(N > k) for N ~ Poisson(m) (scipy.special.pdtrc)
   real(dp) function pdtrc(k, m)
      integer, intent(in) :: k
      real(dp), intent(in) :: m
      if (k < 0) then
         pdtrc = 1.0_dp
      else if (m == 0.0_dp) then
         pdtrc = 0.0_dp
      else
         pdtrc = igam(real(k + 1, dp), m)
      end if
   end function pdtrc

   !> Poisson probability mass exp(k log m - log k! - m)
   pure real(dp) function poisson_pmf(k, m)
      integer, intent(in) :: k
      real(dp), intent(in) :: m
      if (m == 0.0_dp) then
         poisson_pmf = merge(1.0_dp, 0.0_dp, k == 0)
      else
         poisson_pmf = exp(real(k, dp)*log(m) - log_gamma(real(k + 1, dp)) - m)
      end if
   end function poisson_pmf

   !> smallest count k with P(N > k) <= q (poisson.isf)
   integer function poisson_isf(q, m) result(k)
      real(dp), intent(in) :: q, m
      integer :: lo, hi, mid
      lo = 0
      hi = max(1, ceiling(m))
      do while (pdtrc(hi, m) > q)
         hi = 2*hi
      end do
      do while (lo < hi)
         mid = (lo + hi)/2
         if (pdtrc(mid, m) > q) then
            lo = mid + 1
         else
            hi = mid
         end if
      end do
      k = lo
   end function poisson_isf

   !> normalized Poisson weights of counts 0..K, K the first count whose upper tail is below
   !> tail_tolerance, and that omitted tail probability (_poisson_weights)
   subroutine poisson_weights(mean, tail_tolerance, max_terms, weights, tail)
      real(dp), intent(in) :: mean, tail_tolerance
      integer, intent(in) :: max_terms
      real(dp), allocatable, intent(out) :: weights(:)
      real(dp), intent(out) :: tail
      integer :: low, high, middle, k
      if (.not. is_finite(tail_tolerance) .or. tail_tolerance <= 0.0_dp .or. tail_tolerance >= 1.0_dp) &
         error stop 'tail_tolerance must be finite and in (0, 1)'
      if (max_terms < 1) error stop 'max_terms must be a positive integer'
      if (.not. is_finite(mean) .or. mean < 0.0_dp) error stop 'the Poisson mean must be finite and non-negative'
      low = ceiling(mean)
      high = max_terms - 1
      if (low > high) error stop 'Poisson truncation did not reach tail_tolerance within max_terms'
      if (pdtrc(high, mean) > tail_tolerance) error stop 'Poisson truncation did not reach tail_tolerance within max_terms'
      do while (low < high)
         middle = (low + high)/2
         if (pdtrc(middle, mean) > tail_tolerance) then
            low = middle + 1
         else
            high = middle
         end if
      end do
      tail = pdtrc(low, mean)
      allocate (weights(low + 1))
      do k = 0, low
         weights(k + 1) = poisson_pmf(k, mean)
      end do
      weights = weights/sum(weights)
   end subroutine poisson_weights

   !> -lambda (exp(jump_size) - 1): normalized-forward drift compensating the jumps
   real(dp) function log_forward_jump_compensator(intensity, jump_size) result(drift)
      real(dp), intent(in) :: intensity, jump_size
      if (.not. is_finite(intensity) .or. intensity < 0.0_dp) error stop 'intensity must be finite and non-negative'
      if (.not. is_finite(jump_size)) error stop 'jump_size must be finite'
      drift = 0.0_dp
      if (intensity == 0.0_dp) return
      drift = -intensity*expm1_exact(jump_size)
      if (.not. is_finite(drift)) error stop 'the jump compensator must be finite'
   end function log_forward_jump_compensator


   ! ---------------------------------------------------------------- translation

   !> source indices and weights of a deterministic translation (_interpolation_data)
   subroutine interpolation_data(grid, jump_size, coordinate, target, left, right, wl, wr)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: jump_size
      integer, intent(in) :: coordinate
      real(dp), allocatable, intent(out) :: target(:), wl(:), wr(:)
      integer, allocatable, intent(out) :: left(:), right(:)
      integer :: n, i, r
      real(dp) :: point, w
      n = grid%size()
      if (coordinate == JUMP_ADDITIVE) then
         target = grid%nodes + jump_size
      else
         target = grid%nodes*exp(jump_size)
      end if
      allocate (left(n), right(n), wl(n), wr(n))
      do i = 1, n
         point = target(i)
         if (point <= grid%nodes(1)) then
            left(i) = 1; right(i) = 1; wl(i) = 1.0_dp; wr(i) = 0.0_dp
         else if (point >= grid%nodes(n)) then
            left(i) = n; right(i) = n; wl(i) = 1.0_dp; wr(i) = 0.0_dp
         else
            r = searchsorted_left(grid%nodes, point)
            if (point == grid%nodes(r)) then
               left(i) = r; right(i) = r; wl(i) = 1.0_dp; wr(i) = 0.0_dp
            else
               w = (point - grid%nodes(r - 1))/(grid%nodes(r) - grid%nodes(r - 1))
               left(i) = r - 1; right(i) = r; wl(i) = 1.0_dp - w; wr(i) = w
            end if
         end if
      end do
   end subroutine interpolation_data

   !> backward interpolation, or its quadrature-weighted transpose
   function apply_interpolation(grid, state, direction, left, right, wl, wr) result(r)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: state(:), wl(:), wr(:)
      integer, intent(in) :: direction, left(:), right(:)
      real(dp) :: r(size(state))
      real(dp) :: weighted(size(state))
      integer :: i
      if (direction == PDE_BACKWARD) then
         r = wl*state(left) + wr*state(right)
         return
      end if
      weighted = grid%weights*state
      r = 0.0_dp
      do i = 1, size(state)
         r(left(i)) = r(left(i)) + wl(i)*weighted(i)
      end do
      do i = 1, size(state)
         r(right(i)) = r(right(i)) + wr(i)*weighted(i)
      end do
      r = r/grid%weights
   end function apply_interpolation

   function new_translation_jump(grid, intensity, jump_size, coordinate) result(j)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: intensity, jump_size
      integer, intent(in), optional :: coordinate
      type(translation_jump_t) :: j
      if (.not. is_finite(intensity) .or. intensity < 0.0_dp) error stop 'intensity must be finite and non-negative'
      if (.not. is_finite(jump_size)) error stop 'jump_size must be finite'
      j%grid = grid
      j%intensity = intensity
      j%jump_size = jump_size
      if (present(coordinate)) j%coordinate = coordinate
      if (j%coordinate == JUMP_LEVEL_MULTIPLICATIVE .and. grid%nodes(1) < 0.0_dp) &
         error stop 'level-multiplicative jumps require a non-negative grid'
      call interpolation_data(grid, jump_size, j%coordinate, j%target_nodes, j%left_indices, j%right_indices, &
                              j%left_weights, j%right_weights)
   end function new_translation_jump

   function tj_translate(self, values, direction) result(r)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      integer, intent(in) :: direction
      real(dp) :: r(size(values))
      r = apply_interpolation(self%grid, values, direction, self%left_indices, self%right_indices, &
                              self%left_weights, self%right_weights)
   end function tj_translate

   function make_jump_diagnostics(grid, before, after, direction, kind, step_size, intensity_step, poisson_terms, &
                                  retained, truncated) result(d)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: before(:), after(:), step_size, intensity_step, retained, truncated
      integer, intent(in) :: direction, kind, poisson_terms
      type(jump_step_diagnostics_t) :: d
      integer :: n
      n = size(after)
      d%kind = kind
      d%direction = direction
      d%step_size = step_size
      d%intensity_step = intensity_step
      d%poisson_terms = poisson_terms
      d%retained_probability = retained
      d%truncated_probability = truncated
      d%mass_before = nan(); d%mass_after = nan(); d%mass_change = nan()
      d%first_moment_before = nan(); d%first_moment_after = nan(); d%first_moment_change = nan()
      d%lower_boundary_mass_change = nan(); d%upper_boundary_mass_change = nan(); d%negative_mass = nan()
      if (direction == PDE_FORWARD) then
         d%mass_before = grid%integrate(before)
         d%mass_after = grid%integrate(after)
         d%mass_change = d%mass_after - d%mass_before
         d%first_moment_before = grid%integrate(grid%nodes*before)
         d%first_moment_after = grid%integrate(grid%nodes*after)
         d%first_moment_change = d%first_moment_after - d%first_moment_before
         d%lower_boundary_mass_change = grid%weights(1)*(after(1) - before(1))
         d%upper_boundary_mass_change = grid%weights(n)*(after(n) - before(n))
         d%negative_mass = -grid%integrate(min(after, 0.0_dp))
      end if
      d%minimum_value = minval(after)
      d%maximum_value = maxval(after)
   end function make_jump_diagnostics

   !> one translation with its density diagnostics
   function tj_translation_step(self, values, direction) result(res)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      integer, intent(in) :: direction
      type(jump_step_result_t) :: res
      res%values = self%translate(values, direction)
      res%diagnostics = make_jump_diagnostics(self%grid, values, res%values, direction, JUMP_TRANSLATION, 0.0_dp, &
                                              0.0_dp, 1, 1.0_dp, 0.0_dp)
   end function tj_translation_step

   !> intensity * (translation - identity)
   function tj_apply_generator(self, values, direction) result(r)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      integer, intent(in) :: direction
      real(dp) :: r(size(values))
      r = self%intensity*(self%translate(values, direction) - values)
   end function tj_apply_generator

   !> explicit Euler step of the jump generator (positivity requires intensity*step <= 1)
   function tj_explicit_step(self, values, direction, step_size, enforce_positivity_stability) result(res)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:), step_size
      integer, intent(in) :: direction
      logical, intent(in), optional :: enforce_positivity_stability
      type(jump_step_result_t) :: res
      logical :: enforce
      enforce = .true.
      if (present(enforce_positivity_stability)) enforce = enforce_positivity_stability
      if (.not. is_finite(step_size) .or. step_size < 0.0_dp) error stop 'step_size must be finite and non-negative'
      if (enforce .and. self%intensity*step_size > 1.0_dp) &
         error stop 'intensity * step_size must not exceed one for a positivity-preserving explicit jump step'
      res%values = values + step_size*self%apply_generator(values, direction)
      res%diagnostics = make_jump_diagnostics(self%grid, values, res%values, direction, JUMP_EXPLICIT_EULER, &
                                              step_size, self%intensity*step_size, 2, 1.0_dp, 0.0_dp)
   end function tj_explicit_step

   !> exact compound-Poisson semigroup: each count interpolated at its total displacement
   function tj_poisson_step(self, values, direction, step_size, tail_tolerance, max_terms) result(res)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:), step_size
      integer, intent(in) :: direction
      real(dp), intent(in), optional :: tail_tolerance
      integer, intent(in), optional :: max_terms
      type(jump_step_result_t) :: res
      real(dp), allocatable :: w(:), target(:), wl(:), wr(:)
      integer, allocatable :: left(:), right(:)
      real(dp) :: tail, tol
      integer :: mt, count
      tol = 1.0e-14_dp; mt = 10000
      if (present(tail_tolerance)) tol = tail_tolerance
      if (present(max_terms)) mt = max_terms
      if (.not. is_finite(step_size) .or. step_size < 0.0_dp) error stop 'step_size must be finite and non-negative'
      call poisson_weights(self%intensity*step_size, tol, mt, w, tail)
      allocate (res%values(size(values)))
      res%values = 0.0_dp
      do count = 0, size(w) - 1
         if (count == 0) then
            res%values = res%values + w(1)*values
         else
            call interpolation_data(self%grid, count*self%jump_size, self%coordinate, target, left, right, wl, wr)
            res%values = res%values + w(count + 1)*apply_interpolation(self%grid, values, direction, left, right, wl, wr)
         end if
      end do
      res%diagnostics = make_jump_diagnostics(self%grid, values, res%values, direction, JUMP_COMPOUND_POISSON, &
                                              step_size, self%intensity*step_size, size(w), 1.0_dp - tail, tail)
   end function tj_poisson_step

   !> translation along one tensor-grid axis (axis 1: x, axis 2: y)
   function tj_translate_tensor(self, values, grid, axis, direction) result(r)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      type(tensor_grid2d_t), intent(in) :: grid
      integer, intent(in) :: axis, direction
      real(dp) :: r(size(values, 1), size(values, 2))
      integer :: i
      if (axis == 1) then
         call check_matching(self%grid, grid%x)
         do i = 1, size(values, 2)
            r(:, i) = self%translate(values(:, i), direction)
         end do
      else if (axis == 2) then
         call check_matching(self%grid, grid%y)
         do i = 1, size(values, 1)
            r(i, :) = self%translate(values(i, :), direction)
         end do
      else
         error stop 'axis must be one (x) or two (y)'
      end if
   end function tj_translate_tensor

   subroutine check_matching(expected, received)
      type(grid1d_t), intent(in) :: expected, received
      if (expected%size() /= received%size()) error stop 'translation grid does not match the selected tensor axis'
      if (any(expected%nodes /= received%nodes)) error stop 'translation grid does not match the selected tensor axis'
   end subroutine check_matching

   function tj_apply_tensor_generator(self, values, grid, axis, direction) result(r)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      type(tensor_grid2d_t), intent(in) :: grid
      integer, intent(in) :: axis, direction
      real(dp) :: r(size(values, 1), size(values, 2))
      r = self%intensity*(self%translate_tensor(values, grid, axis, direction) - values)
   end function tj_apply_tensor_generator

   function tj_poisson_step_tensor(self, values, grid, axis, direction, step_size, tail_tolerance, max_terms) result(r)
      class(translation_jump_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :), step_size
      type(tensor_grid2d_t), intent(in) :: grid
      integer, intent(in) :: axis, direction
      real(dp), intent(in), optional :: tail_tolerance
      integer, intent(in), optional :: max_terms
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp), allocatable :: w(:)
      type(translation_jump_t) :: count_jump
      real(dp) :: tail, tol
      integer :: mt, count
      tol = 1.0e-14_dp; mt = 10000
      if (present(tail_tolerance)) tol = tail_tolerance
      if (present(max_terms)) mt = max_terms
      if (.not. is_finite(step_size) .or. step_size < 0.0_dp) error stop 'step_size must be finite and non-negative'
      call poisson_weights(self%intensity*step_size, tol, mt, w, tail)
      r = 0.0_dp
      do count = 0, size(w) - 1
         if (count == 0) then
            r = r + w(1)*values
         else
            count_jump = new_translation_jump(self%grid, self%intensity, count*self%jump_size, self%coordinate)
            r = r + w(count + 1)*count_jump%translate_tensor(values, grid, axis, direction)
         end if
      end do
   end function tj_poisson_step_tensor

   !> symmetric half jump / diffusion / half jump step on a 1-D grid
   function strang_split_step(values, direction, step_size, jump, diffusion_step, tail_tolerance) result(r)
      real(dp), intent(in) :: values(:), step_size
      integer, intent(in) :: direction
      type(translation_jump_t), intent(in) :: jump
      procedure(diffusion_step_iface) :: diffusion_step
      real(dp), intent(in), optional :: tail_tolerance
      real(dp) :: r(size(values))
      type(jump_step_result_t) :: first, second
      real(dp) :: tol
      tol = 1.0e-14_dp
      if (present(tail_tolerance)) tol = tail_tolerance
      if (.not. is_finite(step_size) .or. step_size < 0.0_dp) error stop 'step_size must be finite and non-negative'
      first = jump%poisson_step(values, direction, 0.5_dp*step_size, tol)
      second = jump%poisson_step(diffusion_step(first%values, direction, step_size), direction, 0.5_dp*step_size, tol)
      r = second%values
   end function strang_split_step

   ! ---------------------------------------------------------------- exponential marks

   !> kernel for marks of mean 1/rate; side JUMP_DOWN moves x down; EXTERIOR_CLAMP extends the
   !> endpoint value, EXTERIOR_ZERO kills the overshoot
   function new_exponential_jump_kernel(grid, rate, side, exterior) result(k)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: rate
      integer, intent(in), optional :: side, exterior
      type(exponential_jump_kernel_t) :: k
      real(dp), allocatable :: nodes(:), z(:), mean_decay(:)
      integer :: n, i
      if (.not. is_finite(rate) .or. rate <= 0.0_dp) error stop 'rate must be finite and positive'
      k%grid = grid
      k%rate = rate
      if (present(side)) k%side = side
      if (present(exterior)) k%exterior = exterior
      n = grid%size()
      if (k%side == JUMP_DOWN) then
         nodes = grid%nodes
         z = rate*grid%spacings
      else
         nodes = grid%nodes(n:1:-1)
         z = rate*grid%spacings(n - 1:1:-1)
      end if
      k%decay = exp(-z)
      k%exterior_probability = exp(-rate*abs(nodes - nodes(1)))
      if (k%side == JUMP_UP) k%exterior_probability = k%exterior_probability(n:1:-1)
      allocate (k%far(n - 1), k%near(n - 1))
      do i = 1, n - 1
         if (z(i) < 1e-3_dp) then
            k%far(i) = z(i)*(0.5_dp + z(i)*(-1.0_dp/3.0_dp + z(i)*(1.0_dp/8.0_dp - z(i)/30.0_dp)))
            k%near(i) = z(i)*(0.5_dp + z(i)*(-1.0_dp/6.0_dp + z(i)*(1.0_dp/24.0_dp - z(i)/120.0_dp)))
         else
            mean_decay = [-expm1_exact(-z(i))/z(i)]
            k%far(i) = mean_decay(1) - k%decay(i)
            k%near(i) = 1.0_dp - mean_decay(1)
         end if
      end do
   end function new_exponential_jump_kernel

   !> exp(x) - 1 accurate for all x (for the kernel weights)
   pure real(dp) function expm1_exact(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = exp(x)
      if (u == 1.0_dp) then
         expm1_exact = x
      else if (u - 1.0_dp == -1.0_dp) then
         expm1_exact = -1.0_dp
      else
         expm1_exact = (u - 1.0_dp)*x/log(u)
      end if
   end function expm1_exact

   !> backward expectation or its weighted forward adjoint along the first axis of values
   function ek_apply_matrix(self, values, direction) result(r)
      class(exponential_jump_kernel_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp) :: o(size(values, 1), size(values, 2)), res(size(values, 1), size(values, 2))
      real(dp) :: w(size(values, 1)), carry(size(values, 2))
      integer :: n, i, j
      logical :: clamp
      n = size(values, 1)
      if (n /= self%grid%size()) error stop 'values must match the kernel grid on the jump axis'
      if (.not. all(is_finite(values))) error stop 'values must be finite'
      clamp = self%exterior == EXTERIOR_CLAMP
      if (self%side == JUMP_DOWN) then
         o = values
         w = self%grid%weights
      else
         o = values(n:1:-1, :)
         w = self%grid%weights(n:1:-1)
      end if
      res = 0.0_dp
      if (direction == PDE_BACKWARD) then
         if (clamp) res(1, :) = o(1, :)
         do i = 2, n
            do j = 1, size(o, 2)
               res(i, j) = self%decay(i - 1)*res(i - 1, j) + self%far(i - 1)*o(i - 1, j) + self%near(i - 1)*o(i, j)
            end do
         end do
      else
         do j = 1, size(o, 2)
            o(:, j) = o(:, j)*w
         end do
         carry = o(n, :)
         do i = n, 2, -1
            do j = 1, size(o, 2)
               res(i, j) = res(i, j) + self%near(i - 1)*carry(j)
               res(i - 1, j) = res(i - 1, j) + self%far(i - 1)*carry(j)
               carry(j) = o(i - 1, j) + self%decay(i - 1)*carry(j)
            end do
         end do
         if (clamp) res(1, :) = res(1, :) + carry
         do j = 1, size(o, 2)
            res(:, j) = res(:, j)/w
         end do
      end if
      if (self%side == JUMP_DOWN) then
         r = res
      else
         r = res(n:1:-1, :)
      end if
   end function ek_apply_matrix

   function ek_apply_vector(self, values, direction) result(r)
      class(exponential_jump_kernel_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      integer, intent(in) :: direction
      real(dp) :: r(size(values))
      real(dp) :: m(size(values), 1)
      m(:, 1) = values
      m = self%apply_matrix(m, direction)
      r = m(:, 1)
   end function ek_apply_vector

   !> mass that jumps beyond the domain in one event
   real(dp) function ek_exterior_mass(self, density)
      class(exponential_jump_kernel_t), intent(in) :: self
      real(dp), intent(in) :: density(:)
      ek_exterior_mass = self%grid%integrate(density*self%exterior_probability)
   end function ek_exterior_mass

   !> one common event with independent marks on both axes of an (nx, ny) tensor
   function apply_common_exponential_jump(values, x_kernel, y_kernel, direction) result(r)
      real(dp), intent(in) :: values(:, :)
      type(exponential_jump_kernel_t), intent(in) :: x_kernel, y_kernel
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      r = transpose(y_kernel%apply_matrix(transpose(x_kernel%apply_matrix(values, direction)), direction))
   end function apply_common_exponential_jump

   !> process on a 1-D grid (only x events) or on a tensor grid (y_grid present)
   function new_exponential_jump_process(x_grid, y_grid, x_kernel, x_intensity, y_kernel, y_intensity, &
                                         common_intensity) result(p)
      type(grid1d_t), intent(in) :: x_grid
      type(grid1d_t), intent(in), optional :: y_grid
      type(exponential_jump_kernel_t), intent(in), optional :: x_kernel, y_kernel
      real(dp), intent(in), optional :: x_intensity, y_intensity, common_intensity
      type(exponential_jump_process_t) :: p
      real(dp), allocatable :: ex(:, :), ey(:, :), w(:, :)
      integer :: nx, ny
      logical :: hx, hy
      p%x_grid = x_grid
      p%is_tensor = present(y_grid)
      if (p%is_tensor) p%y_grid = y_grid
      if (present(x_intensity)) p%x_intensity = x_intensity
      if (present(y_intensity)) p%y_intensity = y_intensity
      if (present(common_intensity)) p%common_intensity = common_intensity
      if (.not. (is_finite(p%x_intensity) .and. p%x_intensity >= 0.0_dp .and. is_finite(p%y_intensity) .and. &
                 p%y_intensity >= 0.0_dp .and. is_finite(p%common_intensity) .and. p%common_intensity >= 0.0_dp)) &
         error stop 'intensities must be finite and nonnegative'
      p%total_intensity = p%x_intensity + p%y_intensity + p%common_intensity
      if (.not. p%is_tensor .and. (present(y_kernel) .or. p%y_intensity /= 0.0_dp .or. p%common_intensity /= 0.0_dp)) &
         error stop 'y and common events require a tensor grid'
      if (present(x_kernel)) then
         p%x_kernel = x_kernel
         p%has_x_kernel = .true.
         if (any(x_kernel%grid%nodes /= x_grid%nodes)) error stop 'kernel grid nodes differ from process grid nodes'
      else if (p%x_intensity + p%common_intensity /= 0.0_dp) then
         error stop 'an active clock requires a kernel on each affected axis'
      end if
      if (p%is_tensor) then
         if (present(y_kernel)) then
            p%y_kernel = y_kernel
            p%has_y_kernel = .true.
            if (any(y_kernel%grid%nodes /= y_grid%nodes)) error stop 'kernel grid nodes differ from process grid nodes'
         else if (p%y_intensity + p%common_intensity /= 0.0_dp) then
            error stop 'an active clock requires a kernel on each affected axis'
         end if
      end if
      if (p%total_intensity /= 0.0_dp) then
         p%px = p%x_intensity/p%total_intensity
         p%py = p%y_intensity/p%total_intensity
         p%pc = p%common_intensity/p%total_intensity
      end if
      nx = x_grid%size()
      ny = 1
      if (p%is_tensor) ny = y_grid%size()
      allocate (ex(nx, ny), ey(nx, ny))
      ex = 0.0_dp; ey = 0.0_dp
      hx = (p%px /= 0.0_dp .or. p%pc /= 0.0_dp) .and. p%x_kernel%exterior == EXTERIOR_ZERO
      hy = (p%py /= 0.0_dp .or. p%pc /= 0.0_dp) .and. p%y_kernel%exterior == EXTERIOR_ZERO
      if (hx) ex = spread(p%x_kernel%exterior_probability, 2, ny)
      if (hy) ey = spread(p%y_kernel%exterior_probability, 1, nx)
      if (hx .or. hy) then
         if (p%is_tensor) then
            w = spread(x_grid%weights, 2, ny)*spread(y_grid%weights, 1, nx)
         else
            w = reshape(x_grid%weights, [nx, 1])
         end if
         p%exit_weights = w*(p%px*ex + p%py*ey + p%pc*(ex + (1.0_dp - ex)*ey))
      end if
   end function new_exponential_jump_process

   subroutine ep_validate_grid_1d(self, grid)
      class(exponential_jump_process_t), intent(in) :: self
      type(grid1d_t), intent(in) :: grid
      if (self%is_tensor) error stop 'solver and jump process must use matching grid nodes'
      if (grid%size() /= self%x_grid%size()) error stop 'solver and jump process must use matching grid nodes'
      if (any(grid%nodes /= self%x_grid%nodes)) error stop 'solver and jump process must use matching grid nodes'
   end subroutine ep_validate_grid_1d

   subroutine ep_validate_grid_2d(self, grid)
      class(exponential_jump_process_t), intent(in) :: self
      type(tensor_grid2d_t), intent(in) :: grid
      if (.not. self%is_tensor) error stop 'solver and jump process must use matching grid nodes'
      if (grid%nx() /= self%x_grid%size() .or. grid%ny() /= self%y_grid%size()) &
         error stop 'solver and jump process must use matching grid nodes'
      if (any(grid%x%nodes /= self%x_grid%nodes) .or. any(grid%y%nodes /= self%y_grid%nodes)) &
         error stop 'solver and jump process must use matching grid nodes'
   end subroutine ep_validate_grid_2d

   !> intensity-weighted event mixture in at most two sweeps
   function event(self, values, direction) result(r)
      type(exponential_jump_process_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      integer, intent(in) :: direction
      real(dp) :: r(size(values, 1), size(values, 2))
      real(dp), allocatable :: x(:, :)
      if (self%pc /= 0.0_dp) then
         x = self%x_kernel%apply_matrix(values, direction)
         r = self%px*x + y_apply(self%py*values + self%pc*x)
      else if (self%px /= 0.0_dp) then
         x = self%x_kernel%apply_matrix(values, direction)
         if (self%py == 0.0_dp) then
            r = x
         else
            r = self%px*x + self%py*y_apply(values)
         end if
      else
         r = y_apply(values)
      end if
   contains
      function y_apply(v) result(out)
         real(dp), intent(in) :: v(:, :)
         real(dp) :: out(size(v, 1), size(v, 2))
         out = transpose(self%y_kernel%apply_matrix(transpose(v), direction))
      end function y_apply
   end function event

   !> sum of event-kernel powers with normalized retained Poisson probabilities; forward
   !> killed mass accumulates the one-event overshoot along the surviving states
   function ep_poisson_step(self, values, direction, step_size, tail_tolerance, max_terms) result(res)
      class(exponential_jump_process_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :), step_size
      integer, intent(in) :: direction
      real(dp), intent(in), optional :: tail_tolerance
      integer, intent(in), optional :: max_terms
      type(exponential_jump_step_t) :: res
      real(dp), allocatable :: w(:), term(:, :)
      real(dp) :: tail, tol, lost, killed
      integer :: mt, k
      tol = 1.0e-14_dp; mt = 10000
      if (present(tail_tolerance)) tol = tail_tolerance
      if (present(max_terms)) mt = max_terms
      if (.not. all(is_finite(values))) error stop 'values must be finite'
      if (.not. is_finite(step_size) .or. step_size < 0.0_dp) error stop 'step_size must be finite and non-negative'
      call poisson_weights(self%total_intensity*step_size, tol, mt, w, tail)
      term = values
      res%values = w(1)*term
      lost = 0.0_dp
      killed = 0.0_dp
      do k = 2, size(w)
         if (direction == PDE_FORWARD .and. allocated(self%exit_weights)) then
            lost = lost + sum(self%exit_weights*term)
            killed = killed + w(k)*lost
         end if
         term = event(self, term, direction)
         res%values = res%values + w(k)*term
      end do
      res%poisson_terms = size(w)
      res%truncated_probability = tail
      res%killed_mass = nan()
      if (direction == PDE_FORWARD) res%killed_mass = killed
   end function ep_poisson_step

   ! ---------------------------------------------------------------- fixed x jump

   !> quadrature-weighted forward adjoint of the Poisson interpolation map along x
   function build_forward_translation(grid, intensity, jump_size, dt) result(t)
      type(grid1d_t), intent(in) :: grid
      real(dp), intent(in) :: intensity, jump_size, dt
      type(forward_translation_t) :: t
      real(dp), allocatable :: p(:), x(:), w(:), clamped(:), target(:), frac(:), mass(:)
      integer, allocatable :: left(:), right(:)
      real(dp) :: mean
      integer :: n, last, k, i, m, e
      mean = intensity*dt
      if (.not. is_finite(mean) .or. mean >= 10000.0_dp) &
         error stop 'Poisson step exceeds the count budget; refine the time partition'
      last = max(1, poisson_isf(1e-14_dp, mean))
      if (last >= 10000) error stop 'Poisson step exceeds the count budget; refine the time partition'
      allocate (p(last + 1))
      do k = 0, last
         p(k + 1) = poisson_pmf(k, mean)
      end do
      p = p/sum(p)
      x = grid%nodes
      w = grid%weights
      n = grid%size()
      m = n + 2*n*last
      allocate (t%rows(m), t%cols(m), t%entries(m), clamped(n), left(n), right(n))
      t%rows(1:n) = [(i, i=1, n)]
      t%cols(1:n) = [(i, i=1, n)]
      t%entries(1:n) = p(1)
      clamped = 0.0_dp
      e = n
      do k = 1, last
         target = x + real(k, dp)*jump_size
         where (target < x(1) .or. target > x(n)) clamped = clamped + p(k + 1)
         target = min(max(target, x(1)), x(n))
         do i = 1, n
            right(i) = min(max(searchsorted_left(x, target(i)), 2), n)
         end do
         left = right - 1
         frac = (target - x(left))/(x(right) - x(left))
         mass = p(k + 1)*w
         t%rows(e + 1:e + n) = left
         t%cols(e + 1:e + n) = [(i, i=1, n)]
         t%entries(e + 1:e + n) = mass*(1.0_dp - frac)/w(left)
         e = e + n
         t%rows(e + 1:e + n) = right
         t%cols(e + 1:e + n) = [(i, i=1, n)]
         t%entries(e + 1:e + n) = mass*frac/w(right)
         e = e + n
      end do
      t%clamped_weights = clamped*w
      t%dt = dt
   end function build_forward_translation

   !> transition applied to each y column of an (nx, ny) density
   function ft_apply(self, values) result(r)
      class(forward_translation_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      real(dp) :: r(size(values, 1), size(values, 2))
      integer :: k
      r = 0.0_dp
      do k = 1, size(self%entries)
         r(self%rows(k), :) = r(self%rows(k), :) + self%entries(k)*values(self%cols(k), :)
      end do
   end function ft_apply

   !> positive incoming mass whose translated location is outside the x domain
   real(dp) function ft_clamped_mass(self, values, y)
      class(forward_translation_t), intent(in) :: self
      real(dp), intent(in) :: values(:, :)
      type(grid1d_t), intent(in) :: y
      ft_clamped_mass = dot_product(self%clamped_weights, matmul(max(values, 0.0_dp), y%weights))
   end function ft_clamped_mass

end module svm_pde_jumps
