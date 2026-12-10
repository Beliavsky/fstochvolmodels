!> Numeric kinds and constants shared by the fstochvolmodels library.
!>
!> Fortran translation of StochVolModels (https://github.com/ArturSepp/StochVolModels),
!> Copyright (c) 2024 Artur Sepp, MIT License.
module svm_kinds
   use, intrinsic :: iso_fortran_env, only: real64, int32, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan, ieee_is_finite
   implicit none
   private

   integer, parameter, public :: dp = real64
   integer, parameter, public :: i8 = int64
   real(dp), parameter, public :: pi = 3.14159265358979323846264338327950288_dp
   real(dp), parameter, public :: sqrt2 = 1.41421356237309504880168872420969808_dp
   complex(dp), parameter, public :: iu = (0.0_dp, 1.0_dp)

   !> length of option type codes: 'C', 'P', 'IC', 'IP'
   integer, parameter, public :: otype_len = 2

   !> variable whose distribution is priced: log-return, quadratic variance or volatility
   integer, parameter, public :: VAR_LOG_RETURN = 1, VAR_Q_VAR = 2, VAR_SIGMA = 3

   public :: nan, is_nan, is_finite

contains

   !> quiet NaN
   pure function nan() result(x)
      real(dp) :: x
      x = ieee_value(1.0_dp, ieee_quiet_nan)
   end function nan

   pure elemental logical function is_nan(x)
      real(dp), intent(in) :: x
      is_nan = ieee_is_nan(x)
   end function is_nan

   pure elemental logical function is_finite(x)
      real(dp), intent(in) :: x
      is_finite = ieee_is_finite(x)
   end function is_finite

end module svm_kinds
