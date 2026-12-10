!> LogSV densities of the log-return, the annualized quadratic variance and the volatility
!> by Fourier inversion of the affine expansion, compared with Monte Carlo moments,
!> and the analytic volatility moments of Proposition 3.3 (cf. Figs. 2 and 6 of
!> Sepp and Rakhmonov). Densities are written to logsv_densities.csv.
program logsv_densities
   use stochvolmodels
   implicit none
   type(logsv_params_t) :: p
   real(dp), allocatable :: xg(:), qg(:), sg(:), px(:), pq(:), ps(:), x(:), sigma(:), qvar(:), m(:)
   real(dp) :: ttm
   integer :: i, u

   p = logsv_params(sigma0=0.40_dp, theta=0.34_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.40_dp, volvol=0.65_dp)
   ttm = 1.0_dp
   write (*, '(a,a,a,f0.2)') 'params: ', p%to_str(), ', ttm=', ttm
   call print_vol_moments_stability(p)

   xg = linspace(-2.0_dp, 1.5_dp, 351)
   qg = linspace(0.0005_dp, 0.6_dp, 300)
   sg = linspace(0.002_dp, 1.4_dp, 350)
   px = logsv_pdfs(p, ttm, xg)
   pq = logsv_pdfs(p, ttm, qg, variable_type=VAR_Q_VAR)
   ps = logsv_pdfs(p, ttm, sg, variable_type=VAR_SIGMA)

   call set_seed(2)
   call logsv_simulate_terminal_values(p, ttm, 200000, x, sigma, qvar)
   qvar = qvar/ttm

   write (*, '(/,a)') '                     Fourier pdf      Monte Carlo'
   write (*, '(a,2f17.6)') 'mass  log-return  ', sum(px), 1.0_dp
   write (*, '(a,2f17.6)') 'mean  log-return  ', sum(xg*px)/sum(px), mean(x)
   write (*, '(a,2f17.6)') 'stdev log-return  ', sqrt(sum(xg**2*px)/sum(px) - (sum(xg*px)/sum(px))**2), std(x)
   write (*, '(a,2f17.6)') 'mean  qvar/T      ', sum(qg*pq)/sum(pq), mean(qvar)
   write (*, '(a,2f17.6)') 'mean  sigma_T     ', sum(sg*ps)/sum(ps), mean(sigma)
   write (*, '(a,2f17.6)') 'stdev sigma_T     ', sqrt(sum(sg**2*ps)/sum(ps) - (sum(sg*ps)/sum(ps))**2), std(sigma)

   m = compute_analytic_vol_moments(p, ttm, n_terms=8)
   write (*, '(/,a)') 'moments of Y = sigma_T - theta: analytic (k*=8) vs MC'
   do i = 1, 4
      write (*, '(a,i0,a,2f14.6)') '  E[Y^', i, ']  ', m(i), mean((sigma - p%theta)**i)
   end do
   write (*, '(a,2f14.6)') 'E[I_T]/T analytic vs MC', compute_analytic_qvar(p, ttm), mean(qvar)

   open (newunit=u, file='logsv_densities.csv', status='replace', action='write')
   write (u, '(a)') 'x,pdf_x'
   do i = 1, size(xg)
      write (u, '(es15.7,",",es15.7)') xg(i), px(i)
   end do
   close (u)
   write (*, '(/,a)') 'log-return density written to logsv_densities.csv'
end program logsv_densities
