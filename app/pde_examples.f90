!> Finite-difference PDE examples with analytic or Fourier checks
!> (examples/pde_solvers/run_theta_1d.py, run_adi_2d.py, examples/docs/pde_solvers.py and
!> examples/pricers/run_{logsv,local_vol}_pde_pricer.py), and an LSV model priced by PDE and Monte Carlo.
program pde_examples
   use stochvolmodels
   implicit none
   call heat_1d()
   call backward_black_call()
   call poisson_jump_density()
   call heat_2d()
   call logsv_short_expiry()
   call local_vol_flat_surface()
   call lsv_pde_vs_mc()

contains

   !> probability mass and the exact second moment of Brownian diffusion
   subroutine heat_1d()
      type(grid1d_t) :: g
      type(static_provider_1d_t) :: p
      type(pde1d_solver_t) :: solver
      type(pde_solution_1d_t) :: sol
      g = grid1d_uniform(-1.0_dp, 1.0_dp, 101)
      p%coefficients = pde1d_constant_coefficients(g%size(), 0.02_dp, 0.0_dp, 0.0_dp)
      p%is_time_dependent = .false.
      sol = solver%solve(g, p, pair_natural(), PDE_FORWARD, linspace(0.0_dp, 0.25_dp, 65), g%project_delta(0.0_dp))
      write (*, '(a,f12.9,a,es10.3,a)') '1-D heat density: mass ', g%integrate(sol%values), ', variance error ', &
         g%integrate(g%nodes**2*sol%values) - 0.2_dp**2*0.25_dp, ' (exact 0.01)'
   end subroutine heat_1d

   !> six-month ATM call per unit forward by Crank-Nicolson on a log-forward grid
   subroutine backward_black_call()
      type(grid1d_t) :: g
      type(static_provider_1d_t) :: p
      type(pde1d_solver_t) :: solver
      type(pde_solution_1d_t) :: sol
      real(dp), allocatable :: payoff(:)
      real(dp) :: price, black
      g = grid1d_concentrated(-2.0_dp, 2.0_dp, 201, 0.0_dp, 0.15_dp)
      payoff = max(exp(g%nodes) - 1.0_dp, 0.0_dp)
      p%coefficients = pde1d_constant_coefficients(g%size(), 0.02_dp, -0.02_dp, 0.0_dp)
      p%is_time_dependent = .false.
      solver%config%theta = 0.5_dp
      sol = solver%solve(g, p, pair_dirichlet(0.0_dp, payoff(g%size())), PDE_BACKWARD, linspace(0.0_dp, 0.5_dp, 129), &
                         payoff)
      price = np_interp(0.0_dp, g%nodes, sol%values)
      black = 2.0_dp*ncdf(0.2_dp*sqrt(0.5_dp)/2.0_dp) - 1.0_dp
      write (*, '(a,f10.7,a,f10.7)') 'ATM call per unit forward: theta scheme ', price, ', Black ', black
   end subroutine backward_black_call

   !> a forward jump step against a Poisson-weighted sum of shifted Gaussians
   subroutine poisson_jump_density()
      type(grid1d_t) :: g
      type(translation_jump_t) :: jump
      type(jump_step_result_t) :: r
      real(dp), allocatable :: initial(:), mixture(:)
      real(dp), parameter :: ttm = 0.8_dp, intensity = 0.9_dp, size_ = -0.35_dp
      integer :: n
      g = grid1d_uniform(-5.0_dp, 5.0_dp, 1001)
      initial = gauss(g%nodes, 0.0_dp)
      jump = new_translation_jump(g, intensity, size_)
      r = jump%poisson_step(initial, PDE_FORWARD, ttm)
      allocate (mixture(g%size()))
      mixture = 0.0_dp
      do n = 0, 29
         mixture = mixture + poisson_pmf(n, intensity*ttm)*gauss(g%nodes, n*size_)
      end do
      write (*, '(a,f12.9,a,f10.6,a,es9.2)') 'jump density: mass ', g%integrate(r%values), ', mean ', &
         g%integrate(g%nodes*r%values), ', integrated mixture error ', g%integrate(abs(r%values - mixture))
   end subroutine poisson_jump_density

   pure function gauss(x, mu) result(y)
      real(dp), intent(in) :: x(:), mu
      real(dp) :: y(size(x))
      real(dp), parameter :: sd = 0.27_dp
      y = exp(-0.5_dp*((x - mu)/sd)**2)/(sd*sqrt(2.0_dp*pi))
   end function gauss

   !> two-dimensional Gaussian moments with a full mixed covariance (Douglas ADI)
   subroutine heat_2d()
      type(tensor_grid2d_t) :: g
      type(static_provider_2d_t) :: p
      type(pde2d_adi_solver_t) :: solver
      type(pde_solution_2d_t) :: sol
      type(boundary_set_2d_t) :: b
      g = new_tensor_grid2d(grid1d_uniform(-1.0_dp, 1.0_dp, 81), grid1d_uniform(-1.0_dp, 1.0_dp, 81))
      p%coefficients = pde2d_constant_coefficients(81, 81, 0.02_dp, 0.0_dp, 0.045_dp, 0.0_dp, -0.03_dp, 0.0_dp)
      p%is_time_dependent = .false.
      b%x = pair_natural(); b%y = pair_natural()
      sol = solver%solve(g, p, b, PDE_FORWARD, 0.1_dp*linspace(0.0_dp, 1.0_dp, 65)**2, g%project_delta(0.0_dp, 0.0_dp))
      associate (d => sol%diagnostics(size(sol%diagnostics)))
         write (*, '(a,f12.9,a,3f10.6,a)') '2-D heat density: mass ', d%mass, ', moments ', d%variance_x, &
            d%variance_y, d%covariance_xy, ' (exact 0.004 0.009 -0.003)'
      end associate
   end subroutine heat_2d

   !> one-week LogSV smile by the forward ADI pricer against the Fourier pricer
   subroutine logsv_short_expiry()
      type(option_chain_t) :: chain
      type(logsv_pde_pricer_t) :: pricer
      type(logsv_pde_result_t) :: res
      type(logsv_params_t) :: params
      type(vec_t), allocatable :: reference(:)
      real(dp), parameter :: maturity = 7.0_dp/365.0_dp
      chain = new_option_chain([maturity], [100.0_dp], [vec_t([95.0_dp, 100.0_dp, 105.0_dp])], &
                               [cvec_t(['P ', 'C ', 'C '])], discfactors=[0.98_dp])
      params = logsv_params(sigma0=0.2_dp, theta=0.2_dp, kappa1=2.0_dp, kappa2=2.0_dp, beta=-0.5_dp, volvol=0.7_dp)
      pricer%grid = new_tensor_grid2d(grid1d_concentrated(-0.8_dp, 0.8_dp, 241, 0.0_dp, 0.2_dp*sqrt(maturity)), &
                                      grid1d_concentrated(0.0_dp, 0.8_dp, 121, 0.2_dp, 0.05_dp))
      pricer%has_grid = .true.
      pricer%steps_per_interval = [128]
      res = pricer%price_chain_detailed(chain, params)
      reference = logsv_chain_pricer(params, chain, max_phi=6001)
      write (*, '(a,3f10.5,a,f6.3,a,es9.2)') 'one-week LogSV PDE prices ', res%prices(1)%v, &
         ', max error vs Fourier ', maxval(abs(res%prices(1)%v - reference(1)%v))*1e4_dp/98.0_dp, &
         ' bp, negative mass ', res%expiries(1)%negative_mass
   end subroutine logsv_short_expiry

   !> call on a constant local-volatility surface against Black
   subroutine local_vol_flat_surface()
      type(grid1d_t) :: g
      type(local_vol_surface_t) :: surface
      type(local_vol_pde_pricer_t) :: pricer
      type(local_vol_pde_result_t) :: res
      type(option_chain_t) :: chain
      real(dp) :: black
      g = grid1d_concentrated(-2.0_dp, 2.0_dp, 201, 0.0_dp, 0.12_dp)
      surface = new_local_vol_surface([0.5_dp], g, reshape(spread(0.2_dp, 1, g%size()), [1, g%size()]))
      chain = slice_to_chain(0.5_dp, 100.0_dp, [100.0_dp], ['C '])
      pricer%grid = g
      pricer%has_grid = .true.
      pricer%steps_per_interval = 96
      res = pricer%price_chain_detailed(chain, surface)
      black = 100.0_dp*(2.0_dp*ncdf(0.2_dp*sqrt(0.5_dp)/2.0_dp) - 1.0_dp)
      write (*, '(a,f9.5,a,f9.5,a,f7.4,a)') 'local-vol ATM call ', res%prices(1)%v(1), ', Black ', black, &
         ', implied vol ', 100.0_dp*res%implied_vols(1)%v(1), '%'
   end subroutine local_vol_flat_surface

   !> LSV model with a leverage skew, a vol backbone and a fixed downward jump: implied vols
   !> by the forward PDE and by Monte Carlo with 95% confidence bounds on the price
   subroutine lsv_pde_vs_mc()
      type(logsv_params_t) :: params
      type(leverage_surface_t) :: lev
      type(lsv_model_t) :: model
      type(option_chain_t) :: chain
      type(logsv_pde_pricer_t) :: pricer
      type(logsv_pde_result_t) :: pde
      type(lsv_mc_result_t) :: mc
      integer :: i, j
      params = logsv_params(sigma0=0.4_dp, theta=0.35_dp, kappa1=2.0_dp, kappa2=3.0_dp, beta=-0.4_dp, volvol=0.9_dp)
      call params%set_vol_backbone([0.1_dp, 0.5_dp, 2.0_dp], [1.15_dp, 0.9_dp, 1.05_dp])
      lev = new_leverage_surface([0.1_dp, 0.5_dp, 1.0_dp], grid1d_uniform(-1.5_dp, 1.5_dp, 7), &
                                 transpose(reshape([1.25_dp, 1.15_dp, 1.05_dp, 1.0_dp, 0.96_dp, 0.93_dp, 0.9_dp, &
                                                    1.2_dp, 1.1_dp, 1.03_dp, 1.0_dp, 0.97_dp, 0.95_dp, 0.93_dp, &
                                                    1.15_dp, 1.08_dp, 1.02_dp, 1.0_dp, 0.98_dp, 0.96_dp, 0.95_dp], [7, 3])))
      model = new_lsv_model(params, lev, fixed_log_forward_jump_t(intensity=0.5_dp, jump_size=-0.1_dp))
      chain = new_option_chain([0.25_dp, 1.0_dp], [100.0_dp, 100.0_dp], &
                               [vec_t([80.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 120.0_dp]), &
                                vec_t([70.0_dp, 85.0_dp, 100.0_dp, 115.0_dp, 140.0_dp])], &
                               [cvec_t(['P ', 'P ', 'C ', 'C ', 'C ']), cvec_t(['P ', 'P ', 'C ', 'C ', 'C '])])
      pricer%steps_per_interval = [96]
      pde = pricer%price_chain_detailed(chain, model)
      mc = lsv_mc_price_chain(chain, model, lsv_mc_config_t(paths=50000, steps_per_year=180, seed=7))
      write (*, '(/,a)') 'LSV (leverage, backbone, jump): implied vol % by PDE and Monte Carlo'
      write (*, '(a)') '   ttm  strike    PDE IV     MC IV   PDE price  MC 95% interval'
      do i = 1, size(chain%ttms)
         do j = 1, size(chain%strikes_ttms(i)%v)
            write (*, '(f6.2,f8.1,2f10.3,f12.5,a,f9.5,a,f9.5,a)') chain%ttms(i), chain%strikes_ttms(i)%v(j), &
               100.0_dp*pde%implied_vols(i)%v(j), 100.0_dp*mc%implied_vols(i)%v(j), pde%prices(i)%v(j), &
               '  [', mc%expiries(i)%price_lower(j), ',', mc%expiries(i)%price_upper(j), ']'
         end do
      end do
      write (*, '(a,2f12.8)') 'PDE mass at the expiries ', pde%expiries%mass
   end subroutine lsv_pde_vs_mc

end program pde_examples
