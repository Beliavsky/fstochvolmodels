!> Monte Carlo payoff evaluation for vanilla, inverse and quadratic-variance options.
!>
!> Translates stochvolmodels/utils/mc_payoffs.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_mc_payoffs
   use svm_kinds, only: dp, is_finite, VAR_LOG_RETURN, VAR_Q_VAR
   use svm_utils, only: nanmean, nanstd, mean, std, ncdf_exact
   implicit none
   private
   public :: compute_mc_vars_payoff, compute_conditional_mc_payoff

contains

   !> average discounted payoffs over simulated terminal log-returns x0 (or annualized
   !> quadratic variance qvar0/ttm). Simulated spots are recentred on the forward,
   !> which enforces sample put-call parity. Returns prices and standard errors.
   subroutine compute_mc_vars_payoff(x0, qvar0, ttm, forward, strikes, optiontypes, prices, stderrs, &
                                     discfactor, variable_type)
      real(dp), intent(in) :: x0(:), qvar0(:), ttm, forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(out) :: prices(:), stderrs(:)
      real(dp), intent(in), optional :: discfactor
      integer, intent(in), optional :: variable_type
      real(dp), allocatable :: spots(:), und(:), payoff(:)
      real(dp) :: df, correction
      integer :: vt, i
      df = 1.0_dp; vt = VAR_LOG_RETURN
      if (present(discfactor)) df = discfactor
      if (present(variable_type)) vt = variable_type
      spots = forward*exp(x0)
      correction = nanmean(spots) - forward
      spots = spots - correction
      select case (vt)
      case (VAR_LOG_RETURN)
         und = spots
      case (VAR_Q_VAR)
         und = qvar0/ttm
      case default
         error stop 'compute_mc_vars_payoff: variable type not implemented'
      end select
      allocate (payoff(size(x0)))
      do i = 1, size(strikes)
         select case (trim(optiontypes(i)))
         case ('C')
            payoff = max(und - strikes(i), 0.0_dp)
         case ('IC')
            payoff = max(und - strikes(i), 0.0_dp)/spots
         case ('P')
            payoff = max(strikes(i) - und, 0.0_dp)
         case ('IP')
            payoff = max(strikes(i) - und, 0.0_dp)/spots
         case default
            error stop 'unknown option payoff code'
         end select
         prices(i) = df*nanmean(payoff)
         stderrs(i) = df*nanstd(payoff)/sqrt(real(size(x0), dp))
      end do
   end subroutine compute_mc_vars_payoff

   !> conditional Monte Carlo: average Black prices with path-wise forwards
   !> F_i = forward exp(log_forward_ratio_i) and total variances total_var_i;
   !> standard errors use the sample variance across paths
   subroutine compute_conditional_mc_payoff(log_forward_ratio, total_var, forward, strikes, optiontypes, &
                                            prices, stderrs, discfactor)
      real(dp), intent(in) :: log_forward_ratio(:), total_var(:), forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(out) :: prices(:), stderrs(:)
      real(dp), intent(in), optional :: discfactor
      real(dp), allocatable :: values(:), fwd(:)
      real(dp) :: df, f, v, sd, d2, k
      integer :: i, p, n
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      n = size(log_forward_ratio)
      if (n < 2 .or. size(total_var) /= n) error stop 'at least two paired independent paths are required'
      if (any(total_var < 0.0_dp)) error stop 'conditional total variance must be nonnegative'
      fwd = forward*exp(log_forward_ratio)
      allocate (values(n))
      do i = 1, size(strikes)
         k = strikes(i)
         do p = 1, n
            f = fwd(p); v = total_var(p)
            if (v > 1e-300_dp) then
               sd = sqrt(v)
               d2 = (log(f/k) - 0.5_dp*v)/sd
               select case (trim(optiontypes(i)))
               case ('C')
                  values(p) = f*ncdf_exact(d2 + sd) - k*ncdf_exact(d2)
               case ('P')
                  values(p) = k*ncdf_exact(-d2) - f*ncdf_exact(-d2 - sd)
               case ('IC')
                  values(p) = ncdf_exact(d2) - k*exp(v)*ncdf_exact(d2 - sd)/f
               case ('IP')
                  values(p) = k*exp(v)*ncdf_exact(sd - d2)/f - ncdf_exact(-d2)
               case default
                  error stop 'unknown option payoff code'
               end select
            else
               select case (trim(optiontypes(i)))
               case ('C')
                  values(p) = max(f - k, 0.0_dp)
               case ('P')
                  values(p) = max(k - f, 0.0_dp)
               case ('IC')
                  values(p) = max(f - k, 0.0_dp)/f
               case ('IP')
                  values(p) = max(k - f, 0.0_dp)/f
               case default
                  error stop 'unknown option payoff code'
               end select
            end if
         end do
         if (.not. all(is_finite(values))) error stop 'conditional payoff overflow'
         prices(i) = df*mean(values)
         stderrs(i) = df*std(values)/sqrt(real(n - 1, dp))
      end do
   end subroutine compute_conditional_mc_payoff

end module svm_mc_payoffs
