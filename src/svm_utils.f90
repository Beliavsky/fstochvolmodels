!> Numerical utilities: normal distribution, time grids, interpolation, sorting,
!> matrix helpers (inverse, exponential) and ragged-array containers.
!>
!> Translates stochvolmodels/utils/funcs.py and helpers of numpy used by the package.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_utils
   use svm_kinds, only: dp, pi, sqrt2, nan, is_finite
   implicit none
   private

   !> ragged list of real arrays (numba typed List[np.ndarray] in the Python code)
   type, public :: vec_t
      real(dp), allocatable :: v(:)
   end type vec_t

   !> ragged list of option type codes
   type, public :: cvec_t
      character(len=2), allocatable :: v(:)
   end type cvec_t

   !> ragged list of complex arrays
   type, public :: zvec_t
      complex(dp), allocatable :: v(:)
   end type zvec_t

   public :: erfcc, ncdf, npdf, ncdf_exact
   public :: set_time_grid, linspace, interp1, find_nearest, searchsorted_left
   public :: argsort, flatten, mean, std, nanmean, nanstd
   public :: mat_inv, expm, eye
   public :: union_sorted

contains

   !> complementary error function by rational approximation (Numerical Recipes erfcc),
   !> relative accuracy about 1.2e-7; kept for parity with funcs.erfcc
   pure elemental function erfcc(x) result(fcc)
      real(dp), intent(in) :: x
      real(dp) :: fcc, z, t, r
      z = abs(x)
      t = 1.0_dp/(1.0_dp + 0.5_dp*z)
      r = t*exp(-z*z - 1.26551223_dp + t*(1.00002368_dp + t*(0.37409196_dp + t*(0.09678418_dp + &
          t*(-0.18628806_dp + t*(0.27886807_dp + t*(-1.13520398_dp + t*(1.48851587_dp + &
          t*(-0.82215223_dp + t*0.17087277_dp)))))))))
      if (x > 0.0_dp) then
         fcc = r
      else
         fcc = 2.0_dp - r
      end if
   end function erfcc

   !> standard normal cdf using the rational erfc approximation (funcs.ncdf)
   pure elemental function ncdf(x) result(y)
      real(dp), intent(in) :: x
      real(dp) :: y
      y = 1.0_dp - 0.5_dp*erfcc(x/sqrt2)
   end function ncdf

   !> standard normal cdf using the intrinsic erfc (full double precision)
   pure elemental function ncdf_exact(x) result(y)
      real(dp), intent(in) :: x
      real(dp) :: y
      y = 0.5_dp*erfc(-x/sqrt2)
   end function ncdf_exact

   !> normal density with mean mu and standard deviation vol
   pure elemental function npdf(x, mu, vol) result(y)
      real(dp), intent(in) :: x
      real(dp), intent(in), optional :: mu, vol
      real(dp) :: y, m, s
      m = 0.0_dp; s = 1.0_dp
      if (present(mu)) m = mu
      if (present(vol)) s = vol
      y = exp(-0.5_dp*((x - m)/s)**2)/(s*sqrt(2.0_dp*pi))
   end function npdf

   !> simulation time grid: nb_steps = int(ttm*nb_steps_per_year)+1, dt = ttm/nb_steps
   !> (dt is grid_t(2)-grid_t(1) of an evenly spaced grid, as np.linspace)
   subroutine set_time_grid(ttm, nb_steps_per_year, nb_steps, dt, grid_t)
      real(dp), intent(in) :: ttm
      integer, intent(in) :: nb_steps_per_year
      integer, intent(out) :: nb_steps
      real(dp), intent(out) :: dt
      real(dp), allocatable, intent(out), optional :: grid_t(:)
      real(dp), allocatable :: g(:)
      nb_steps = int(ttm*nb_steps_per_year) + 1
      g = linspace(0.0_dp, ttm, nb_steps + 1)
      dt = g(2) - g(1)
      if (present(grid_t)) call move_alloc(g, grid_t)
   end subroutine set_time_grid

   !> numpy.linspace(a, b, n) including the end point
   pure function linspace(a, b, n) result(x)
      real(dp), intent(in) :: a, b
      integer, intent(in) :: n
      real(dp) :: x(n)
      integer :: i
      real(dp) :: step
      if (n == 1) then
         x(1) = a
         return
      end if
      step = (b - a)/real(n - 1, dp)
      do i = 1, n
         x(i) = a + real(i - 1, dp)*step
      end do
      x(n) = b
   end function linspace

   !> numpy.interp: piecewise linear interpolation with constant extrapolation;
   !> xp must be increasing
   pure function interp1(x, xp, fp) result(y)
      real(dp), intent(in) :: x, xp(:), fp(:)
      real(dp) :: y
      integer :: n, j
      n = size(xp)
      if (x <= xp(1)) then
         y = fp(1)
      else if (x >= xp(n)) then
         y = fp(n)
      else
         j = searchsorted_left(xp, x)  ! first index with xp(j) >= x
         if (xp(j) == x) then
            y = fp(j)
         else
            y = fp(j - 1) + (fp(j) - fp(j - 1))*(x - xp(j - 1))/(xp(j) - xp(j - 1))
         end if
      end if
   end function interp1

   !> numpy.searchsorted(a, v, side='left') converted to a 1-based index:
   !> the first i with a(i) >= v, or size(a)+1
   pure integer function searchsorted_left(a, v) result(i)
      real(dp), intent(in) :: a(:), v
      integer :: lo, hi, mid
      lo = 1; hi = size(a) + 1
      do while (lo < hi)
         mid = (lo + hi)/2
         if (a(mid) < v) then
            lo = mid + 1
         else
            hi = mid
         end if
      end do
      i = lo
   end function searchsorted_left

   !> element of sorted array a nearest to value (funcs.find_nearest)
   pure function find_nearest(a, value, is_equal_or_largest) result(y)
      real(dp), intent(in) :: a(:), value
      logical, intent(in), optional :: is_equal_or_largest
      real(dp) :: y
      integer :: idx
      logical :: eol
      eol = .false.
      if (present(is_equal_or_largest)) eol = is_equal_or_largest
      idx = searchsorted_left(a, value)
      if (eol) then
         y = a(min(idx, size(a)))
      else
         if (idx > 1 .and. (idx == size(a) + 1)) then
            y = a(idx - 1)
         else if (idx > 1) then
            if (abs(value - a(idx - 1)) < abs(value - a(idx))) then
               y = a(idx - 1)
            else
               y = a(idx)
            end if
         else
            y = a(idx)
         end if
      end if
   end function find_nearest

   !> stable argsort (insertion sort; arrays here are short)
   pure function argsort(a) result(idx)
      real(dp), intent(in) :: a(:)
      integer :: idx(size(a))
      integer :: i, j, k
      do i = 1, size(a)
         idx(i) = i
      end do
      do i = 2, size(a)
         k = idx(i)
         j = i - 1
         do while (j >= 1)
            if (a(idx(j)) <= a(k)) exit
            idx(j + 1) = idx(j)
            j = j - 1
         end do
         idx(j + 1) = k
      end do
   end function argsort

   !> sorted union of two arrays with duplicates removed (numpy.union1d)
   pure function union_sorted(a, b) result(u)
      real(dp), intent(in) :: a(:), b(:)
      real(dp), allocatable :: u(:)
      real(dp) :: c(size(a) + size(b))
      integer :: idx(size(a) + size(b)), i, n
      c = [a, b]
      idx = argsort(c)
      allocate (u(size(c)))
      n = 0
      do i = 1, size(c)
         if (n == 0) then
            n = 1; u(1) = c(idx(i))
         else if (c(idx(i)) /= u(n)) then
            n = n + 1; u(n) = c(idx(i))
         end if
      end do
      u = u(1:n)
   end function union_sorted

   !> concatenate a ragged list into one flat array (funcs.to_flat_np_array)
   pure function flatten(x) result(y)
      type(vec_t), intent(in) :: x(:)
      real(dp), allocatable :: y(:)
      integer :: i, n, k
      n = 0
      do i = 1, size(x)
         n = n + size(x(i)%v)
      end do
      allocate (y(n))
      k = 0
      do i = 1, size(x)
         y(k + 1:k + size(x(i)%v)) = x(i)%v
         k = k + size(x(i)%v)
      end do
   end function flatten

   pure real(dp) function mean(x)
      real(dp), intent(in) :: x(:)
      mean = sum(x)/real(size(x), dp)
   end function mean

   !> population standard deviation (numpy.std with ddof=0)
   pure real(dp) function std(x)
      real(dp), intent(in) :: x(:)
      real(dp) :: m
      m = mean(x)
      std = sqrt(sum((x - m)**2)/real(size(x), dp))
   end function std

   !> mean ignoring non-finite values (numpy.nanmean)
   pure real(dp) function nanmean(x)
      real(dp), intent(in) :: x(:)
      integer :: n
      n = count(is_finite(x))
      if (n == 0) then
         nanmean = nan()
      else
         nanmean = sum(x, mask=is_finite(x))/real(n, dp)
      end if
   end function nanmean

   !> population standard deviation ignoring non-finite values (numpy.nanstd)
   pure real(dp) function nanstd(x)
      real(dp), intent(in) :: x(:)
      real(dp) :: m
      integer :: n
      n = count(is_finite(x))
      if (n == 0) then
         nanstd = nan()
      else
         m = nanmean(x)
         nanstd = sqrt(sum((x - m)**2, mask=is_finite(x))/real(n, dp))
      end if
   end function nanstd

   pure function eye(n) result(a)
      integer, intent(in) :: n
      real(dp) :: a(n, n)
      integer :: i
      a = 0.0_dp
      do i = 1, n
         a(i, i) = 1.0_dp
      end do
   end function eye

   !> inverse of a small dense matrix by Gauss-Jordan elimination with partial pivoting
   function mat_inv(a, ok) result(b)
      real(dp), intent(in) :: a(:, :)
      logical, intent(out), optional :: ok
      real(dp) :: b(size(a, 1), size(a, 1))
      real(dp) :: w(size(a, 1), 2*size(a, 1)), tmp(2*size(a, 1)), piv
      integer :: n, i, k, p
      n = size(a, 1)
      w(:, 1:n) = a
      w(:, n + 1:) = eye(n)
      if (present(ok)) ok = .true.
      do k = 1, n
         p = k - 1 + maxloc(abs(w(k:n, k)), dim=1)
         if (w(p, k) == 0.0_dp) then
            if (present(ok)) ok = .false.
            b = nan()
            return
         end if
         if (p /= k) then
            tmp = w(k, :); w(k, :) = w(p, :); w(p, :) = tmp
         end if
         piv = w(k, k)
         w(k, :) = w(k, :)/piv
         do i = 1, n
            if (i /= k) w(i, :) = w(i, :) - w(i, k)*w(k, :)
         end do
      end do
      b = w(:, n + 1:)
   end function mat_inv

   !> matrix exponential by scaling and squaring with a degree-13 Pade approximant
   !> (Higham 2005, the algorithm of scipy.linalg.expm)
   function expm(a) result(e)
      real(dp), intent(in) :: a(:, :)
      real(dp) :: e(size(a, 1), size(a, 1))
      real(dp), dimension(size(a, 1), size(a, 1)) :: as, a2, a4, a6, u, v, id
      real(dp), parameter :: b(0:13) = [64764752532480000._dp, 32382376266240000._dp, &
         7771770303897600._dp, 1187353796428800._dp, 129060195264000._dp, 10559470521600._dp, &
         670442572800._dp, 33522128640._dp, 1323241920._dp, 40840800._dp, 960960._dp, &
         16380._dp, 182._dp, 1._dp]
      real(dp), parameter :: theta13 = 5.371920351148152_dp
      real(dp) :: nrm
      integer :: n, s, i
      n = size(a, 1)
      id = eye(n)
      nrm = maxval(sum(abs(a), dim=1))  ! 1-norm
      s = 0
      if (nrm > theta13) s = max(0, ceiling(log(nrm/theta13)/log(2.0_dp)))
      as = a/2.0_dp**s
      a2 = matmul(as, as); a4 = matmul(a2, a2); a6 = matmul(a4, a2)
      u = matmul(as, matmul(a6, b(13)*a6 + b(11)*a4 + b(9)*a2) + b(7)*a6 + b(5)*a4 + b(3)*a2 + b(1)*id)
      v = matmul(a6, b(12)*a6 + b(10)*a4 + b(8)*a2) + b(6)*a6 + b(4)*a4 + b(2)*a2 + b(0)*id
      e = matmul(mat_inv(v - u), v + u)
      do i = 1, s
         e = matmul(e, e)
      end do
   end function expm

end module svm_utils
