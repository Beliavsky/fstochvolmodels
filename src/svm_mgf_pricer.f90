!> Generic option valuation by Fourier inversion of a log moment generating function
!> sampled on a transform grid phi = real_phi + i p.
!>
!> Translates stochvolmodels/utils/mgf_pricer.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_mgf_pricer
   use svm_kinds, only: dp, pi, iu, is_finite, VAR_LOG_RETURN, VAR_Q_VAR, VAR_SIGMA
   use svm_utils, only: linspace
   implicit none
   private

   real(dp), parameter, public :: PHI_CUTOFF_MULTIPLIER = 5.6_dp

   public :: get_phi_grid_size, get_phi_grid, get_psi_grid, get_theta_grid, get_transform_var_grid
   public :: compute_integration_weights, legacy_pricer_weights
   public :: vanilla_slice_pricer_with_mgf_grid, digital_slice_pricer_with_mgf_grid, vanilla_slice_with_weights
   public :: slice_qvar_pricer_with_a_grid, pdf_with_mgf_grid

contains

   !> number of uniform nodes needed to resolve the vanilla inversion kernel
   integer function get_phi_grid_size(vol_scaler) result(n)
      real(dp), intent(in) :: vol_scaler
      if (.not. is_finite(vol_scaler) .or. vol_scaler <= 0.0_dp) error stop 'vol_scaler must be finite and positive'
      n = max(1000, ceiling((PHI_CUTOFF_MULTIPLIER/vol_scaler)/0.10_dp) + 1)
   end function get_phi_grid_size

   !> phi grid real_phi + i*linspace(0, 5.6/vol_scaler, max_phi); real_phi = -0.5 under the
   !> spot (money-market) measure and +0.5 under the inverse measure by default
   function get_phi_grid(is_spot_measure, max_phi, vol_scaler, real_phi) result(phi)
      logical, intent(in), optional :: is_spot_measure
      integer, intent(in), optional :: max_phi
      real(dp), intent(in), optional :: vol_scaler, real_phi
      complex(dp), allocatable :: phi(:)
      logical :: spot
      integer :: n
      real(dp) :: vs, rp
      spot = .true.; n = 1000; vs = 0.28_dp
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(max_phi)) n = max_phi
      if (present(vol_scaler)) vs = vol_scaler
      if (present(real_phi)) then
         rp = real_phi
      else if (spot) then
         rp = -0.5_dp
      else
         rp = 0.5_dp
      end if
      phi = rp + iu*linspace(0.0_dp, PHI_CUTOFF_MULTIPLIER/vs, n)
   end function get_phi_grid

   !> grid for the quadratic variance transform
   function get_psi_grid() result(psi)
      complex(dp), allocatable :: psi(:)
      psi = -0.5_dp + iu*linspace(0.0_dp, 4000.0_dp, 40000)
   end function get_psi_grid

   !> grid for the volatility transform
   function get_theta_grid() result(theta)
      complex(dp), allocatable :: theta(:)
      theta = (0.0_dp, 0.0_dp) + iu*linspace(0.0_dp, 600.0_dp, 5000)
   end function get_theta_grid

   !> transform grids for the selected state variable; the other two grids are constant
   subroutine get_transform_var_grid(variable_type, is_spot_measure, max_phi, vol_scaler, real_phi, &
                                     phi_grid, psi_grid, theta_grid)
      integer, intent(in) :: variable_type
      logical, intent(in) :: is_spot_measure
      integer, intent(in), optional :: max_phi
      real(dp), intent(in), optional :: vol_scaler, real_phi
      complex(dp), allocatable, intent(out) :: phi_grid(:), psi_grid(:), theta_grid(:)
      integer :: n
      select case (variable_type)
      case (VAR_LOG_RETURN)
         phi_grid = get_phi_grid(is_spot_measure, max_phi, vol_scaler, real_phi)
         n = size(phi_grid)
         allocate (psi_grid(n), theta_grid(n))
         psi_grid = (0.0_dp, 0.0_dp); theta_grid = (0.0_dp, 0.0_dp)
      case (VAR_Q_VAR)
         psi_grid = get_psi_grid()
         n = size(psi_grid)
         allocate (phi_grid(n), theta_grid(n))
         if (is_spot_measure) then
            phi_grid = (0.0_dp, 0.0_dp)
         else
            phi_grid = (1.0_dp, 0.0_dp)
         end if
         theta_grid = (0.0_dp, 0.0_dp)
      case (VAR_SIGMA)
         theta_grid = get_theta_grid()
         n = size(theta_grid)
         allocate (phi_grid(n), psi_grid(n))
         phi_grid = (0.0_dp, 0.0_dp); psi_grid = (0.0_dp, 0.0_dp)
      case default
         error stop 'get_transform_var_grid: unknown variable type'
      end select
   end subroutine get_transform_var_grid

   !> validated composite Simpson (odd node count) or trapezoidal weights on the
   !> imaginary part of a uniform grid (compute_integration_weights)
   function compute_integration_weights(var_grid, is_simpson) result(w)
      complex(dp), intent(in) :: var_grid(:)
      logical, intent(in), optional :: is_simpson
      real(dp), allocatable :: w(:)
      real(dp), allocatable :: p(:), steps(:)
      logical :: simpson
      integer :: n, i
      simpson = .true.
      if (present(is_simpson)) simpson = is_simpson
      p = aimag(var_grid)
      n = size(p)
      if (n < merge(3, 2, simpson)) error stop 'integration grid is too short for the selected rule'
      if (.not. all(is_finite(p))) error stop 'integration grid must contain only finite values'
      steps = p(2:) - p(:n - 1)
      if (any(steps <= 0.0_dp)) error stop 'integration grid must be strictly increasing'
      if (any(abs(steps - steps(1)) > 1.0e-12_dp*max(1.0_dp, abs(steps(1))))) &
         error stop 'integration grid must be uniformly spaced'
      allocate (w(n))
      if (simpson) then
         if (mod(n, 2) == 0) error stop 'Simpson integration requires an odd number of grid points'
         w = 2.0_dp
         do i = 2, n, 2
            w(i) = 4.0_dp
         end do
         w(1) = 1.0_dp; w(n) = 1.0_dp
         w = ((p(2) - p(1))/3.0_dp)*w
      else
         w = steps(1)
         w(1) = 0.5_dp*steps(1); w(n) = 0.5_dp*steps(1)
      end if
   end function compute_integration_weights

   !> historical Fourier-pricer weights (_compute_legacy_pricer_weights): Simpson pattern
   !> 1,4,2,4,...,2,1 without node-count checks, or left-point trapezoid
   pure function legacy_pricer_weights(var_grid, is_simpson) result(w)
      complex(dp), intent(in) :: var_grid(:)
      logical, intent(in), optional :: is_simpson
      real(dp) :: w(size(var_grid))
      real(dp) :: p(size(var_grid))
      logical :: simpson
      integer :: n, i
      simpson = .true.
      if (present(is_simpson)) simpson = is_simpson
      p = aimag(var_grid)
      n = size(p)
      if (simpson) then
         w = 2.0_dp
         w(1) = 1.0_dp; w(n) = 1.0_dp
         do i = 2, n, 2  ! odd zero-based indices
            w(i) = 4.0_dp
         end do
         w = ((p(2) - p(1))/3.0_dp)*w
      else
         w(1) = 0.5_dp*(p(2) - p(1))
         w(2:) = p(2:) - p(:n - 1)
      end if
   end function legacy_pricer_weights

   !> European calls and puts from the log-MGF on phi_grid (Eqs. 5.4, 5.13 of Sepp and
   !> Rakhmonov) with the historical uniform-grid weights; non-finite terms are skipped
   function vanilla_slice_pricer_with_mgf_grid(log_mgf_grid, phi_grid, forward, strikes, optiontypes, &
                                               discfactor, is_spot_measure, is_simpson) result(prices)
      complex(dp), intent(in) :: log_mgf_grid(:), phi_grid(:)
      real(dp), intent(in) :: forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      logical, intent(in), optional :: is_spot_measure, is_simpson
      real(dp) :: prices(size(strikes))
      real(dp) :: df
      logical :: spot
      df = 1.0_dp; spot = .true.
      if (present(discfactor)) df = discfactor
      if (present(is_spot_measure)) spot = is_spot_measure
      prices = vanilla_slice_with_weights(log_mgf_grid, phi_grid, legacy_pricer_weights(phi_grid, is_simpson), &
                                          forward, strikes, optiontypes, df, spot, legacy_sum=.true.)
   end function vanilla_slice_pricer_with_mgf_grid

   !> invert the vanilla payoff with integration weights w aligned to the contour phi_grid.
   !> Under the spot measure call = DF (F - K I) and put = DF (K - K I); under the inverse
   !> measure the premium is F DF (1 - I) or F DF (K/F - I). legacy_sum skips non-finite
   !> terms (numpy.nansum) as the historical pricer does (_vanilla_slice_with_weights).
   function vanilla_slice_with_weights(log_mgf_grid, phi_grid, w, forward, strikes, optiontypes, discfactor, &
                                       is_spot_measure, legacy_sum) result(prices)
      complex(dp), intent(in) :: log_mgf_grid(:), phi_grid(:)
      real(dp), intent(in) :: w(:), forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in) :: discfactor
      logical, intent(in) :: is_spot_measure
      logical, intent(in), optional :: legacy_sum
      real(dp) :: prices(size(strikes))
      real(dp) :: p(size(phi_grid)), x, capped, terms
      complex(dp) :: p_payoff(size(phi_grid))
      logical :: nansum
      integer :: i, j
      nansum = .false.
      if (present(legacy_sum)) nansum = legacy_sum
      p = aimag(phi_grid)
      if (all(abs(real(phi_grid)) == 0.5_dp)) then
         p_payoff = cmplx((w/pi)/(p*p + 0.25_dp), 0.0_dp, dp)
      else if (is_spot_measure) then
         p_payoff = -(w/pi)/((phi_grid + 1.0_dp)*phi_grid)
      else
         p_payoff = -(w/pi)/((phi_grid - 1.0_dp)*phi_grid)
      end if
      do i = 1, size(strikes)
         x = log(forward/strikes(i))
         capped = 0.0_dp
         do j = 1, size(phi_grid)
            terms = real(p_payoff(j)*exp(-x*phi_grid(j) + log_mgf_grid(j)), dp)
            if (nansum) then
               if (is_finite(terms)) capped = capped + terms
            else
               capped = capped + terms
            end if
         end do
         if (is_spot_measure) then
            select case (trim(optiontypes(i)))
            case ('C')
               prices(i) = discfactor*(forward - strikes(i)*capped)
            case ('P')
               prices(i) = discfactor*(strikes(i) - strikes(i)*capped)
            case default
               error stop 'vanilla_slice_pricer: option type not implemented'
            end select
         else
            select case (trim(optiontypes(i)))
            case ('IC', 'C')
               prices(i) = forward*discfactor*(1.0_dp - capped)
            case ('IP', 'P')
               prices(i) = forward*discfactor*(exp(-x) - capped)
            case default
               error stop 'vanilla_slice_pricer: option type not implemented'
            end select
         end if
      end do
   end function vanilla_slice_with_weights

   !> digital calls and puts from the log-MGF
   function digital_slice_pricer_with_mgf_grid(log_mgf_grid, phi_grid, forward, strikes, optiontypes, &
                                               discfactor, is_simpson) result(prices)
      complex(dp), intent(in) :: log_mgf_grid(:), phi_grid(:)
      real(dp), intent(in) :: forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      logical, intent(in), optional :: is_simpson
      real(dp) :: prices(size(strikes))
      real(dp) :: dp_(size(phi_grid)), x, dig, df, terms, price
      complex(dp) :: p_payoff(size(phi_grid))
      logical :: all_calls
      integer :: i, j
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      dp_ = legacy_pricer_weights(phi_grid, is_simpson)
      all_calls = all(real(phi_grid) < 0.0_dp)
      if (all_calls) then
         p_payoff = -(dp_/pi)/phi_grid
      else
         p_payoff = (dp_/pi)/phi_grid
      end if
      do i = 1, size(strikes)
         x = log(forward/strikes(i))
         dig = 0.0_dp
         do j = 1, size(phi_grid)
            terms = real(p_payoff(j)*exp(-x*phi_grid(j) + log_mgf_grid(j)), dp)
            if (is_finite(terms)) dig = dig + terms
         end do
         select case (trim(optiontypes(i)))
         case ('C')
            price = merge(dig, 1.0_dp - dig, all_calls)
         case ('P')
            price = merge(1.0_dp - dig, dig, all_calls)
         case default
            error stop 'digital_slice_pricer: option type not implemented'
         end select
         prices(i) = df*price
      end do
   end function digital_slice_pricer_with_mgf_grid

   !> calls on the annualized quadratic variance I_T/T from its log-MGF on psi_grid
   function slice_qvar_pricer_with_a_grid(log_mgf_grid, psi_grid, ttm, strikes, optiontypes, forward, &
                                          discfactor, is_simpson) result(prices)
      complex(dp), intent(in) :: log_mgf_grid(:), psi_grid(:)
      real(dp), intent(in) :: ttm, strikes(:), forward
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      logical, intent(in), optional :: is_simpson
      real(dp) :: prices(size(strikes))
      real(dp) :: dp_(size(psi_grid)), df, price, terms
      complex(dp) :: p_payoff(size(psi_grid))
      integer :: i, j
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      dp_ = legacy_pricer_weights(psi_grid, is_simpson)
      p_payoff = (dp_/pi)/(psi_grid*psi_grid)
      do i = 1, size(strikes)
         price = 0.0_dp
         do j = 1, size(psi_grid)
            terms = real(p_payoff(j)*exp((strikes(i)*ttm)*psi_grid(j) + log_mgf_grid(j)), dp)
            if (is_finite(terms)) price = price + terms
         end do
         price = max(df*price/ttm, 1e-10_dp)
         if (trim(optiontypes(i)) /= 'C') error stop 'slice_qvar_pricer: only calls are implemented'
         prices(i) = price
      end do
   end function slice_qvar_pricer_with_a_grid

   !> density on space_grid of (x - shift)/scale from its log-MGF on transform_var_grid
   function pdf_with_mgf_grid(log_mgf_grid, transform_var_grid, space_grid, shift, scale, is_simpson) result(pdf)
      complex(dp), intent(in) :: log_mgf_grid(:), transform_var_grid(:)
      real(dp), intent(in) :: space_grid(:)
      real(dp), intent(in), optional :: shift, scale
      logical, intent(in), optional :: is_simpson
      real(dp) :: pdf(size(space_grid))
      real(dp) :: w(size(transform_var_grid)), sh, sc, z, terms
      integer :: i, j
      sh = 0.0_dp; sc = 1.0_dp
      if (present(shift)) sh = shift
      if (present(scale)) sc = scale
      w = legacy_pricer_weights(transform_var_grid, is_simpson)/pi
      do i = 1, size(space_grid)
         z = (space_grid(i) - sh)/sc
         pdf(i) = 0.0_dp
         do j = 1, size(transform_var_grid)
            terms = real(w(j)*exp(z*transform_var_grid(j) + log_mgf_grid(j)), dp)
            if (is_finite(terms)) pdf(i) = pdf(i) + terms
         end do
      end do
      pdf = (space_grid(2) - space_grid(1))*pdf
   end function pdf_with_mgf_grid

end module svm_mgf_pricer
