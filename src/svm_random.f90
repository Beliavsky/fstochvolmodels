!> Mersenne Twister MT19937 random generator reproducing numpy.random.RandomState.
!>
!> RandomState(seed) uses init_genrand(seed), 53-bit doubles built from two 32-bit
!> draws, and the legacy polar Box-Muller Gaussian that caches the second variate.
!> With the same integer seed, rng_normal fills arrays with exactly the values of
!> RandomState(seed).normal(0, 1, size) in C (row-major) order. A Fortran array
!> w(nb_path, nb_steps) filled in column-major order therefore holds the numpy array
!> of shape (nb_steps, nb_path) used by the Python Monte Carlo code.
!>
!> MT19937: M. Matsumoto and T. Nishimura (1998), ACM TOMACS 8(1), 3-30.
module svm_random
   use svm_kinds, only: dp, i8
   implicit none
   private

   integer, parameter :: n_mt = 624, m_mt = 397
   integer(i8), parameter :: mask32 = 4294967295_i8
   integer(i8), parameter :: matrix_a = 2567483615_i8   ! 0x9908b0df
   integer(i8), parameter :: upper_mask = 2147483648_i8 ! 0x80000000
   integer(i8), parameter :: lower_mask = 2147483647_i8 ! 0x7fffffff

   type, public :: rng_t
      integer(i8) :: mt(0:n_mt - 1) = 0
      integer :: mti = n_mt + 1
      logical :: has_gauss = .false.
      real(dp) :: gauss = 0.0_dp
   contains
      procedure :: seed => rng_seed
      procedure :: next_u32 => rng_next_u32
      procedure :: uniform => rng_uniform
      procedure :: normal => rng_normal_scalar
   end type rng_t

   !> process-wide generator used when no generator is passed (numba global state)
   type(rng_t), public, save, target :: global_rng

   interface rng_normal
      module procedure rng_normal_1d, rng_normal_2d
   end interface rng_normal

   public :: rng_normal, set_seed

contains

   !> seed the global generator (funcs.set_seed)
   subroutine set_seed(seed)
      integer, intent(in) :: seed
      call global_rng%seed(seed)
   end subroutine set_seed

   subroutine rng_seed(self, seed)
      class(rng_t), intent(inout) :: self
      integer, intent(in) :: seed
      integer :: i
      integer(i8) :: s, prev
      s = iand(int(seed, i8), mask32)
      self%mt(0) = s
      do i = 1, n_mt - 1
         prev = self%mt(i - 1)
         ! 1812433253 * (prev ^ (prev >> 30)) + i, modulo 2**32 without int64 overflow
         self%mt(i) = iand(mul32(1812433253_i8, ieor(prev, ishft(prev, -30))) + int(i, i8), mask32)
      end do
      self%mti = n_mt
      self%has_gauss = .false.
      self%gauss = 0.0_dp
   end subroutine rng_seed

   !> (a*b) mod 2**32 for a, b < 2**32 using 16-bit limbs
   pure integer(i8) function mul32(a, b) result(c)
      integer(i8), intent(in) :: a, b
      integer(i8) :: alo, ahi, blo, bhi
      alo = iand(a, 65535_i8); ahi = ishft(a, -16)
      blo = iand(b, 65535_i8); bhi = ishft(b, -16)
      c = iand(alo*blo + ishft(iand(ahi*blo + alo*bhi, 65535_i8), 16), mask32)
   end function mul32

   integer(i8) function rng_next_u32(self) result(y)
      class(rng_t), intent(inout) :: self
      integer :: kk
      if (self%mti >= n_mt) then
         if (self%mti == n_mt + 1) call self%seed(5489)
         do kk = 0, n_mt - m_mt - 1
            y = ior(iand(self%mt(kk), upper_mask), iand(self%mt(kk + 1), lower_mask))
            self%mt(kk) = ieor(ieor(self%mt(kk + m_mt), ishft(y, -1)), merge(matrix_a, 0_i8, iand(y, 1_i8) == 1_i8))
         end do
         do kk = n_mt - m_mt, n_mt - 2
            y = ior(iand(self%mt(kk), upper_mask), iand(self%mt(kk + 1), lower_mask))
            self%mt(kk) = ieor(ieor(self%mt(kk + (m_mt - n_mt)), ishft(y, -1)), &
                               merge(matrix_a, 0_i8, iand(y, 1_i8) == 1_i8))
         end do
         y = ior(iand(self%mt(n_mt - 1), upper_mask), iand(self%mt(0), lower_mask))
         self%mt(n_mt - 1) = ieor(ieor(self%mt(m_mt - 1), ishft(y, -1)), merge(matrix_a, 0_i8, iand(y, 1_i8) == 1_i8))
         self%mti = 0
      end if
      y = self%mt(self%mti)
      self%mti = self%mti + 1
      ! tempering
      y = ieor(y, ishft(y, -11))
      y = ieor(y, iand(ishft(y, 7), 2636928640_i8))    ! 0x9d2c5680
      y = ieor(y, iand(ishft(y, 15), 4022730752_i8))   ! 0xefc60000
      y = ieor(y, ishft(y, -18))
      y = iand(y, mask32)
   end function rng_next_u32

   !> uniform double in [0, 1) with 53-bit resolution (random_sample)
   real(dp) function rng_uniform(self) result(u)
      class(rng_t), intent(inout) :: self
      integer(i8) :: a, b
      a = ishft(self%next_u32(), -5)
      b = ishft(self%next_u32(), -6)
      u = (real(a, dp)*67108864.0_dp + real(b, dp))/9007199254740992.0_dp
   end function rng_uniform

   !> standard normal by the legacy polar method of numpy (legacy_gauss)
   real(dp) function rng_normal_scalar(self) result(z)
      class(rng_t), intent(inout) :: self
      real(dp) :: x1, x2, r2, f
      if (self%has_gauss) then
         z = self%gauss
         self%has_gauss = .false.
         self%gauss = 0.0_dp
         return
      end if
      do
         x1 = 2.0_dp*self%uniform() - 1.0_dp
         x2 = 2.0_dp*self%uniform() - 1.0_dp
         r2 = x1*x1 + x2*x2
         if (r2 < 1.0_dp .and. r2 /= 0.0_dp) exit
      end do
      f = sqrt(-2.0_dp*log(r2)/r2)
      self%gauss = f*x1
      self%has_gauss = .true.
      z = f*x2
   end function rng_normal_scalar

   !> fill x with standard normals in storage order
   subroutine rng_normal_1d(x, rng)
      real(dp), intent(out) :: x(:)
      type(rng_t), intent(inout), optional, target :: rng
      integer :: i
      if (present(rng)) then
         do i = 1, size(x)
            x(i) = rng%normal()
         end do
      else
         do i = 1, size(x)
            x(i) = global_rng%normal()
         end do
      end if
   end subroutine rng_normal_1d

   !> fill x(n_fast, n_slow) column by column; equals numpy normal(size=(n_slow, n_fast))
   subroutine rng_normal_2d(x, rng)
      real(dp), intent(out) :: x(:, :)
      type(rng_t), intent(inout), optional, target :: rng
      integer :: i, j
      do j = 1, size(x, 2)
         if (present(rng)) then
            do i = 1, size(x, 1)
               x(i, j) = rng%normal()
            end do
         else
            do i = 1, size(x, 1)
               x(i, j) = global_rng%normal()
            end do
         end if
      end do
   end subroutine rng_normal_2d

end module svm_random
