!> Tridiagonal algebra for implicit PDE line solves: application, Thomas LU factorization
!> without pivoting (with a scale-aware near-zero pivot test) and repeated solves.
!>
!> Translates stochvolmodels/pde_solvers/tridiagonal.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_pde_tridiagonal
   use svm_kinds, only: dp
   implicit none
   private

   !> Thomas factors: multipliers (n-1), pivots (n), upper (n-1)
   type, public :: tridiag_lu_t
      real(dp), allocatable :: multipliers(:), pivots(:), upper(:)
   contains
      procedure :: solve => lu_solve
   end type tridiag_lu_t

   !> matrix with sub-diagonal lower (n-1), diagonal (n) and super-diagonal upper (n-1)
   type, public :: tridiag_t
      real(dp), allocatable :: lower(:), diagonal(:), upper(:)
   contains
      procedure :: size => td_size
      procedure :: apply => td_apply
      procedure :: factor => td_factor
      procedure :: solve => td_solve
      procedure :: row_sums => td_row_sums
   end type tridiag_t

contains

   pure integer function td_size(self)
      class(tridiag_t), intent(in) :: self
      td_size = size(self%diagonal)
   end function td_size

   !> matrix-vector product in the summation order of the Python operator
   pure function td_apply(self, values) result(r)
      class(tridiag_t), intent(in) :: self
      real(dp), intent(in) :: values(:)
      real(dp) :: r(size(values))
      integer :: n
      n = size(values)
      r = self%diagonal*values
      r(:n - 1) = r(:n - 1) + self%upper*values(2:)
      r(2:) = r(2:) + self%lower*values(:n - 1)
   end function td_apply

   pure function td_row_sums(self) result(s)
      class(tridiag_t), intent(in) :: self
      real(dp) :: s(size(self%diagonal))
      integer :: n
      n = size(self%diagonal)
      s = self%diagonal
      s(:n - 1) = s(:n - 1) + self%upper
      s(2:) = s(2:) + self%lower
   end function td_row_sums

   !> Thomas factorization; stops on a pivot below 64 eps max(1, |entries|) n
   function td_factor(self, pivot_tolerance) result(lu)
      class(tridiag_t), intent(in) :: self
      real(dp), intent(in), optional :: pivot_tolerance
      type(tridiag_lu_t) :: lu
      real(dp) :: tol, scale
      integer :: i, n
      n = size(self%diagonal)
      scale = max(1.0_dp, maxval(abs(self%diagonal)), maxval(abs(self%lower)), maxval(abs(self%upper)))
      if (present(pivot_tolerance)) then
         tol = pivot_tolerance
      else
         tol = 64.0_dp*epsilon(1.0_dp)*scale*real(n, dp)
      end if
      lu%pivots = self%diagonal
      allocate (lu%multipliers(n - 1))
      do i = 1, n - 1
         if (abs(lu%pivots(i)) <= tol) error stop 'tridiagonal factorization encountered a near-zero pivot'
         lu%multipliers(i) = self%lower(i)/lu%pivots(i)
         lu%pivots(i + 1) = lu%pivots(i + 1) - lu%multipliers(i)*self%upper(i)
      end do
      if (abs(lu%pivots(n)) <= tol) error stop 'tridiagonal factorization encountered a near-zero pivot'
      lu%upper = self%upper
   end function td_factor

   pure function lu_solve(self, rhs) result(x)
      class(tridiag_lu_t), intent(in) :: self
      real(dp), intent(in) :: rhs(:)
      real(dp) :: x(size(rhs))
      integer :: i, n
      n = size(rhs)
      x = rhs
      do i = 2, n
         x(i) = x(i) - self%multipliers(i - 1)*x(i - 1)
      end do
      x(n) = x(n)/self%pivots(n)
      do i = n - 1, 1, -1
         x(i) = (x(i) - self%upper(i)*x(i + 1))/self%pivots(i)
      end do
   end function lu_solve

   function td_solve(self, rhs, pivot_tolerance) result(x)
      class(tridiag_t), intent(in) :: self
      real(dp), intent(in) :: rhs(:)
      real(dp), intent(in), optional :: pivot_tolerance
      real(dp) :: x(size(rhs))
      type(tridiag_lu_t) :: lu
      lu = self%factor(pivot_tolerance)
      x = lu%solve(rhs)
   end function td_solve

end module svm_pde_tridiagonal
