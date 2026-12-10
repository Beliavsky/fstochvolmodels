!> Fractional kernel K(t) = t^(H - 1/2) / Gamma(H + 1/2) of the rough log-normal Volterra model
!> and its Markovian approximations K^N(t) = sum_i w_i exp(-x_i t):
!>
!> * the squared L2 error on [0, T] with its gradient, the error with optimal weights for given
!>   nodes, its bounded node optimization and the European rule of Bayer and Breneis (2023)
!>   (models/rough_logsv/rough_kernel.py: error_l2, error_l2_optimal_weights,
!>   optimize_error_l2, european_rule);
!> * the mean, variance-swap level and leverage moment functionals for the fractional kernel
!>   (product integration with Richardson extrapolation) and for K^N (matrix exponential of
!>   the linear moment system), the moment fit of K^N, mass errors and step rules
!>   (models/rough_logsv/kernel_fit.py);
!> * the constrained positive kernel fit (models/rough_logsv/_constrained_kernel.py);
!> * the LogSV kernel choice by H (models/logsv/kernel.py: approximate_kernel).
!>
!> The local optimizers differ from scipy's (L-BFGS-B, differential evolution, trust-region
!> least squares): SLSQP with the analytic gradient for the L2 node optimization, a seeded
!> differential evolution with Nelder-Mead polish for the moment fit, and the projected
!> Levenberg-Marquardt of svm_least_squares for the constrained fit. Fitted kernels agree
!> with Python to the accuracy at which the optima are determined.
!> Christian Bayer and Simon Breneis (2023), Markovian approximations of stochastic Volterra
!> equations with the fractional kernel, Quantitative Finance 23(1), 53-70.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_rough_kernel
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: expm
   use svm_pde_jumps, only: igam
   use svm_random, only: rng_t
   use svm_optimize, only: objective_t, minimize_slsqp
   use svm_least_squares, only: residual_function_t, least_squares, least_squares_result_t
   implicit none
   private

   integer, parameter, public :: KERNEL_RULE_EUROPEAN = 1, KERNEL_RULE_MOMENT_FIT = 2
   integer, parameter, public :: MOMENT_MEAN = 1, MOMENT_LEVEL = 2, MOMENT_LEVERAGE = 3
   real(dp), parameter, public :: STEP_RULE_CONSTANT = 0.4_dp
   real(dp), parameter, public :: MATURITY_FRACTIONS(5) = [1.0_dp/52.0_dp, 1.0_dp/12.0_dp, 0.25_dp, 0.5_dp, 1.0_dp]
   !> default fit parameter sets (sigma0, theta, kappa1, vartheta), one per column
   real(dp), parameter, public :: DEFAULT_FIT_PARAMS(4, 6) = reshape([0.5_dp, 0.5_dp, 1.0_dp, 0.3_dp, &
                                                                       0.5_dp, 0.5_dp, 1.0_dp, 0.6_dp, &
                                                                       0.5_dp, 0.5_dp, 4.0_dp, 0.4_dp, &
                                                                       0.5_dp, 0.5_dp, 4.0_dp, 0.8_dp, &
                                                                       0.5_dp, 0.5_dp, 8.0_dp, 1.0_dp, &
                                                                       0.6_dp, 0.4_dp, 2.0_dp, 0.5_dp], [4, 6])

   !> fit_positive_kernel result
   type, public :: positive_kernel_fit_t
      real(dp), allocatable :: nodes(:), weights(:), parameters(:)
      logical :: success = .false.
      character(len=32) :: status = ''
      integer :: solver_status = 0, nfev = 0, calls = 0, numerical_failure_calls = 0
      real(dp) :: objective = 0.0_dp, max_training_relative_error = 0.0_dp, weight_sum = 0.0_dp, max_node = 0.0_dp
   end type positive_kernel_fit_t

   type, extends(objective_t) :: l2_nodes_objective_t
      real(dp) :: h = 0.3_dp, t = 1.0_dp
   contains
      procedure :: f => l2_obj_f
      procedure :: fg => l2_obj_fg
   end type l2_nodes_objective_t

   type, extends(residual_function_t) :: constrained_residual_t
      real(dp), allocatable :: params(:, :), times(:), targets(:, :, :)
      integer :: n_nodes = 1, calls = 0, failures = 0
      real(dp) :: node_min = 0.0_dp, node_cap = 0.0_dp, weight_floor = 0.0_dp, weight_cap = 0.0_dp
   contains
      procedure :: residual => constrained_residual
   end type constrained_residual_t

   public :: fractional_kernel, kernel_norm, error_l2, error_l2_optimal_weights, optimize_error_l2, european_rule
   public :: fractional_moment_targets, markov_moment_targets, kernel_moment_loss, fit_kernel_to_moments
   public :: kernel_mass_errors, max_time_step, max_weight_sum, fit_positive_kernel, approximate_kernel

contains

   ! ---------------------------------------------------------------- fractional kernel

   elemental real(dp) function fractional_kernel(h, t)
      real(dp), intent(in) :: h, t
      fractional_kernel = t**(h - 0.5_dp)/gamma(h + 0.5_dp)
   end function fractional_kernel

   !> L^p norm of the fractional kernel on [0, T]
   real(dp) function kernel_norm(h, t, p)
      real(dp), intent(in) :: h, t
      real(dp), intent(in), optional :: p
      real(dp) :: pp
      pp = 2.0_dp
      if (present(p)) pp = p
      kernel_norm = t**(h - 0.5_dp + 1.0_dp/pp)/(gamma(0.5_dp + h)*(1.0_dp + pp*h - pp/2.0_dp)**(1.0_dp/pp))
   end function kernel_norm

   !> exp(-x) with underflow to zero beyond -log(tiny)/2
   elemental real(dp) function exp_underflow(x)
      real(dp), intent(in) :: x
      real(dp) :: log_eps
      log_eps = -log(tiny(1.0_dp))/2.0_dp
      if (x > log_eps) then
         exp_underflow = 0.0_dp
      else
         exp_underflow = exp(-x)
      end if
   end function exp_underflow

   !> squared L2 error of K^N on [0, T]; grad (optional): derivative by (nodes, weights)
   subroutine error_l2(h, nodes_in, weights_in, t, err, grad)
      real(dp), intent(in) :: h, nodes_in(:), weights_in(:), t
      real(dp), intent(out) :: err
      real(dp), intent(out), optional :: grad(:)
      real(dp) :: nodes(size(nodes_in)), weights(size(nodes_in)), wm(size(nodes_in), size(nodes_in))
      real(dp) :: nm(size(nodes_in), size(nodes_in)), en(size(nodes_in), size(nodes_in)), gi(size(nodes_in))
      real(dp) :: ev(size(nodes_in)), first(size(nodes_in), size(nodes_in))
      integer :: n, i, j
      n = size(nodes_in)
      nodes = min(max(nodes_in, 1e-8_dp), 1e150_dp)
      weights = min(weights_in, 1e75_dp)
      do j = 1, n
         wm(:, j) = weights*weights(j)
         nm(:, j) = nodes + nodes(j)
      end do
      do i = 1, n
         gi(i) = igam(h + 0.5_dp, nodes(i)*t)
      end do
      en = exp_underflow(nm*t)
      err = t**(2.0_dp*h)/(2.0_dp*h*gamma(h + 0.5_dp)**2) + sum(wm/nm*(1.0_dp - en)) - &
            2.0_dp*sum(weights/nodes**(h + 0.5_dp)*gi)
      if (.not. present(grad)) return
      ev = 0.0_dp
      where (nodes*t < 300.0_dp) ev = exp(-t*nodes)/nodes
      first = wm/(nm*nm)*(1.0_dp - (1.0_dp + nm*t)*en)
      grad(1:n) = -2.0_dp*sum(first, dim=2) - 2.0_dp*weights*(t**(h + 0.5_dp)/gamma(h + 0.5_dp)*ev - &
                                                             (h + 0.5_dp)*nodes**(-h - 1.5_dp)*gi)
      grad(n + 1:2*n) = 2.0_dp*matmul((1.0_dp - en)/nm, weights) - 2.0_dp*nodes**(-(h + 0.5_dp))*gi
   end subroutine error_l2

   !> squared L2 error with the optimal weights for the nodes; grad (optional) by nodes
   subroutine error_l2_optimal_weights(h, t, nodes_in, err, opt_weights, grad)
      real(dp), intent(in) :: h, t, nodes_in(:)
      real(dp), intent(out) :: err
      real(dp), allocatable, intent(out) :: opt_weights(:)
      real(dp), intent(out), optional :: grad(:)
      real(dp), allocatable :: nodes(:), a(:, :), b(:), v(:), nm(:, :), en(:, :), gi(:), ev(:), ag(:, :), bg(:)
      integer, allocatable :: perm(:)
      real(dp) :: node, g1, c, aa, bb, a_grad, b_grad, nt
      integer :: n, i, j, k
      n = size(nodes_in)
      g1 = gamma(h + 0.5_dp)
      if (n == 1) then
         node = max(1e-4_dp, nodes_in(1))
         nt = node*t
         aa = (1.0_dp - exp_underflow(2.0_dp*nt))/(2.0_dp*node)
         bb = -2.0_dp*igam(h + 0.5_dp, nt)/node**(h + 0.5_dp)
         c = 0.0_dp
         if (h > 0.0_dp) c = t**(2.0_dp*h)/(2.0_dp*h*g1**2)
         err = c - 0.25_dp*bb*(bb/aa)
         opt_weights = [-0.5_dp*bb/aa]
         if (present(grad)) then
            a_grad = (-1.0_dp + (1.0_dp + 2.0_dp*nt)*exp_underflow(2.0_dp*nt))/(4.0_dp*node**2)
            b_grad = -2.0_dp*(nt**(h + 0.5_dp)*exp_underflow(nt)/g1 - (h + 0.5_dp)*igam(h + 0.5_dp, nt))/node**(h + 1.5_dp)
            grad(1) = 0.5_dp*(a_grad*(bb/aa) - b_grad)*(bb/aa)
         end if
         return
      end if
      ! enforce a minimal relative spacing of 1.01 in sorted order
      perm = sort_index(nodes_in)
      nodes = nodes_in(perm)
      nodes(1) = max(1e-4_dp, nodes(1))
      do i = 1, n - 1
         if (1.01_dp*nodes(i) > nodes(i + 1)) nodes(i + 1) = nodes(i)*1.01_dp
      end do
      block
         real(dp) :: back(n)
         back(perm) = nodes
         nodes = back
      end block
      allocate (nm(n, n), a(n, n), b(n), gi(n))
      do j = 1, n
         nm(:, j) = nodes + nodes(j)
      end do
      do k = 1, n
         gi(k) = igam(h + 0.5_dp, nodes(k)*t)
      end do
      en = exp_underflow(nm*t)
      a = (1.0_dp - en)/nm
      b = -2.0_dp*gi/nodes**(h + 0.5_dp)
      c = t**(2.0_dp*h)/(2.0_dp*h*g1**2)
      v = solve_spd(a, b)
      err = 0.25_dp*dot_product(v, matmul(a, v)) - 0.5_dp*dot_product(b, v) + c
      opt_weights = -0.5_dp*v
      if (.not. present(grad)) return
      ev = exp_underflow(nodes*t)
      ag = (-1.0_dp + (1.0_dp + nm*t)*en)/nm**2
      bg = -2.0_dp*((nodes*t)**(h + 0.5_dp)*ev/g1 - (h + 0.5_dp)*gi)/nodes**(h + 1.5_dp)
      grad(1:n) = 0.5_dp*v*matmul(ag, v) - 0.5_dp*bg*v
   end subroutine error_l2_optimal_weights

   !> indices sorting x ascending
   function sort_index(x) result(p)
      real(dp), intent(in) :: x(:)
      integer :: p(size(x))
      integer :: i, j, t
      p = [(i, i = 1, size(x))]
      do i = 2, size(x)
         t = p(i)
         j = i - 1
         do while (j >= 1)
            if (x(p(j)) <= x(t)) exit
            p(j + 1) = p(j)
            j = j - 1
         end do
         p(j + 1) = t
      end do
   end function sort_index

   !> Gaussian elimination with partial pivoting (the Gram systems can be ill-conditioned)
   function solve_spd(a0, b0) result(x)
      real(dp), intent(in) :: a0(:, :), b0(:)
      real(dp) :: x(size(b0)), a(size(b0), size(b0)), b(size(b0)), row(size(b0)), t
      integer :: n, k, p, i
      n = size(b0)
      a = a0; b = b0
      do k = 1, n
         p = k - 1 + maxloc(abs(a(k:n, k)), 1)
         if (p /= k) then
            row = a(k, :); a(k, :) = a(p, :); a(p, :) = row
            t = b(k); b(k) = b(p); b(p) = t
         end if
         do i = k + 1, n
            t = a(i, k)/a(k, k)
            a(i, k:n) = a(i, k:n) - t*a(k, k:n)
            b(i) = b(i) - t*b(k)
         end do
      end do
      do i = n, 1, -1
         x(i) = (b(i) - sum(a(i, i + 1:n)*x(i + 1:n)))/a(i, i)
      end do
   end function solve_spd

   function l2_obj_f(self, x) result(fx)
      class(l2_nodes_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp) :: fx
      real(dp), allocatable :: w(:)
      call error_l2_optimal_weights(self%h, self%t, exp(x), fx, w)
   end function l2_obj_f

   subroutine l2_obj_fg(self, x, fx, g)
      class(l2_nodes_objective_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: fx, g(:)
      real(dp), allocatable :: w(:)
      call error_l2_optimal_weights(self%h, self%t, exp(x), fx, w, g)
      g = exp(x)*g
   end subroutine l2_obj_fg

   !> bound-constrained quasi-Newton minimization with the analytic gradient of obj%fg:
   !> BFGS on the free variables with a projected backtracking line search (in place of
   !> scipy's L-BFGS-B); stops when the projected gradient or the relative decrease is below tol
   subroutine projected_bfgs(obj, x, lb, ub, tol, max_iter)
      class(objective_t), intent(inout) :: obj
      real(dp), intent(inout) :: x(:)
      real(dp), intent(in) :: lb(:), ub(:), tol
      integer, intent(in) :: max_iter
      real(dp) :: hinv(size(x), size(x)), g(size(x)), gn(size(x)), d(size(x)), xn(size(x)), s(size(x)), y(size(x))
      real(dp) :: pg(size(x)), f, fn, alpha, sy, slope, hy(size(x))
      logical :: free(size(x))
      integer :: n, it, k, i
      n = size(x)
      x = min(max(x, lb), ub)
      call obj%fg(x, f, g)
      hinv = 0.0_dp
      do i = 1, n
         hinv(i, i) = 1.0_dp
      end do
      do it = 1, max_iter
         pg = g
         where (x <= lb .and. g > 0.0_dp) pg = 0.0_dp
         where (x >= ub .and. g < 0.0_dp) pg = 0.0_dp
         if (maxval(abs(pg)) <= tol) exit
         free = pg /= 0.0_dp
         d = -matmul(hinv, g)
         where (.not. free) d = 0.0_dp
         slope = dot_product(g, d)
         if (slope >= 0.0_dp) then
            hinv = 0.0_dp
            do i = 1, n
               hinv(i, i) = 1.0_dp
            end do
            d = -pg
            slope = dot_product(g, d)
         end if
         alpha = 1.0_dp
         do k = 1, 60
            xn = min(max(x + alpha*d, lb), ub)
            call obj%fg(xn, fn, gn)
            if (is_finite(fn) .and. fn <= f + 1e-4_dp*dot_product(g, xn - x)) exit
            alpha = 0.5_dp*alpha
         end do
         if (.not. (is_finite(fn) .and. fn <= f)) exit
         s = xn - x
         y = gn - g
         sy = dot_product(s, y)
         if (sy > 1e-12_dp*sqrt(dot_product(s, s)*dot_product(y, y))) then
            hy = matmul(hinv, y)
            do i = 1, n
               hinv(:, i) = hinv(:, i) + ((sy + dot_product(y, hy))*s*s(i)/sy**2) - (hy*s(i) + s*hy(i))/sy
            end do
         end if
         if (f - fn <= tol*max(abs(f), abs(fn), 1.0_dp) .and. maxval(abs(s)) <= sqrt(tol)) then
            x = xn; f = fn; g = gn
            exit
         end if
         x = xn; f = fn; g = gn
      end do
   end subroutine projected_bfgs

   !> optimize the nodes for the L2 error with optimal weights (method 'gradient');
   !> returns sqrt of the error, nodes and weights (the start if the optimum is worse)
   subroutine optimize_error_l2(h, n, t, tol, bound, init_nodes, err, nodes, weights)
      real(dp), intent(in) :: h, t, tol
      integer, intent(in) :: n
      real(dp), intent(in), optional :: bound
      real(dp), intent(in), optional :: init_nodes(:)
      real(dp), intent(out) :: err
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      type(l2_nodes_objective_t), target :: obj
      real(dp), allocatable :: x(:), lb(:), ub(:), w0(:), original(:)
      real(dp) :: bnd, lower, e0, e1
      integer :: i
      bnd = 1e100_dp
      if (present(bound)) bnd = bound
      if (present(init_nodes)) then
         nodes = init_nodes
      else
         nodes = [(exp(log(min(bnd, 5.0_dp**min(140, n - 1)/t))*real(i - 1, dp)/max(n - 1, 1)), i = 1, n)]
      end if
      lower = 1.0_dp/(10.0_dp*n*t)*((0.5_dp - h)/0.4_dp)**2
      nodes = min(max(nodes, lower), bnd)
      call error_l2_optimal_weights(h, t, nodes, e0, w0)
      original = nodes
      obj%h = h
      obj%t = t
      x = log(nodes)
      lb = [(log(lower), i = 1, n)]
      ub = [(log(bnd), i = 1, n)]
      call projected_bfgs(obj, x, lb, ub, tol**2, 15000)
      nodes = exp(x)
      call error_l2_optimal_weights(h, t, nodes, e1, weights)
      if (h > 0.0_dp) then
         if (e1 > 2.0_dp*max(e0, 1e-9_dp)) then
            err = sqrt(max(e0, 0.0_dp))
            nodes = original
            weights = w0
            return
         end if
         err = sqrt(max(e1, 0.0_dp))
      else
         if (e1 > 0.5_dp*e0) then
            err = e0
            nodes = original
            weights = w0
            return
         end if
         err = e1
      end if
   end subroutine optimize_error_l2

   !> European rule of Bayer and Breneis: nodes added one at a time with growing bounds
   subroutine european_rule(h, n, t, nodes, weights)
      real(dp), intent(in) :: h, t
      integer, intent(in) :: n
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      real(dp), allocatable :: last_nodes(:), n4(:), w4(:), n5(:), w5(:), n6(:), w6(:)
      real(dp) :: l_step, bound, error_, e_cur, e4, e5, e6, l4, l5, l6
      integer :: current_n, increase_n
      integer, allocatable :: p(:)
      if (h <= 0.0_dp) error stop 'european_rule requires H > 0'
      call optimizing(1, 1e-6_dp, -1.0_dp, error_, nodes, weights)
      if (n == 1) return
      l_step = 1.15_dp
      bound = maxval(nodes)/l_step
      current_n = 1
      last_nodes = nodes
      do while (current_n < n)
         increase_n = 0
         l_step = 1.15_dp
         do while (increase_n < 2)
            bound = bound*l_step
            call optimizing(current_n + 1, 1e-7_dp/current_n, bound, error_, nodes, weights)
            p = sort_index(nodes)
            nodes = nodes(p)
            weights = weights(p)
            if (minval(nodes(2:)/nodes(:size(nodes) - 1)) < 1.4_dp .or. abs(minval(weights)) < 1e-2_dp .or. &
                abs(minval(weights(2:)/weights(:size(weights) - 1))) < 0.4_dp) then
               increase_n = 0
               l_step = 1.15_dp
            else
               block
                  real(dp), allocatable :: nn(:), ww(:)
                  call optimizing(current_n, 1e-7_dp/current_n, bound, e_cur, nn, ww)
               end block
               if (error_ < e_cur) then
                  increase_n = increase_n + 1
                  if (l_step > 1.06_dp) then
                     l_step = 1.05_dp
                     bound = bound/1.15_dp
                  end if
               else
                  increase_n = 0
                  l_step = 1.15_dp
               end if
            end if
         end do
         current_n = current_n + 1
         last_nodes = nodes
      end do
      if (n >= 4) return
      if (n == 2) then
         l4 = bound*2.0_dp; l5 = bound*3.0_dp; l6 = bound*4.0_dp
      else
         l4 = bound; l5 = bound*1.25_dp; l6 = bound*1.5_dp
      end if
      call optimizing(n, 1e-8_dp, l4, e4, n4, w4)
      call optimizing(n, 1e-8_dp, l5, e5, n5, w5)
      call optimizing(n, 1e-8_dp, l6, e6, n6, w6)
      if (e4 <= e5 .and. e4 <= e6) then
         nodes = n4; weights = w4
      else if (e5 <= e6) then
         nodes = n5; weights = w5
      else
         nodes = n6; weights = w6
      end if
   contains
      subroutine optimizing(nn, tol_, bound_, e, nod_out, w_out)
         integer, intent(in) :: nn
         real(dp), intent(in) :: tol_, bound_
         real(dp), intent(out) :: e
         real(dp), allocatable, intent(out) :: nod_out(:), w_out(:)
         real(dp), allocatable :: nod(:)
         integer :: k
         if (nn == 1) then
            nod = [1.0_dp/t]
         else
            allocate (nod(nn))
            if (size(last_nodes) == nn) then
               nod = last_nodes
            else
               nod(1:nn - 1) = last_nodes
               nod(nn) = bound_
            end if
         end if
         nod = nod/1.03_dp**[(min(real(k*k, dp), 100.0_dp), k = 1, nn)]
         if (bound_ > 0.0_dp) then
            call optimize_error_l2(h, nn, t, tol_, bound_, nod, e, nod_out, w_out)
         else
            call optimize_error_l2(h, nn, t, tol_, init_nodes=nod, err=e, nodes=nod_out, weights=w_out)
         end if
      end subroutine optimizing
   end subroutine european_rule

   ! ---------------------------------------------------------------- moment functionals

   !> mean, level and leverage at one maturity by product integration on n_grid cells
   subroutine fractional_moments_on_grid(hurst, sigma0, theta, kappa1, vartheta, maturity, n_grid, m3)
      real(dp), intent(in) :: hurst, sigma0, theta, kappa1, vartheta, maturity
      integer, intent(in) :: n_grid
      real(dp), intent(out) :: m3(3)
      real(dp), allocatable :: tt(:), c1(:), c2(:), f(:), cum_k(:), g1(:), m(:), g2(:), v(:), vbar(:)
      real(dp) :: alpha, dt, denom, conv, vden
      integer :: i, k
      alpha = hurst + 0.5_dp
      dt = maturity/n_grid
      tt = [(k*dt, k = 0, n_grid)]
      c1 = [(((k + 1.0_dp)**alpha - real(k, dp)**alpha)*dt**alpha/gamma(alpha + 1.0_dp), k = 0, n_grid - 1)]
      c2 = [(((k + 1.0_dp)**(2.0_dp*hurst) - real(k, dp)**(2.0_dp*hurst))*dt**(2.0_dp*hurst)/ &
             (2.0_dp*hurst*gamma(alpha)**2), k = 0, n_grid - 1)]
      allocate (f(0:n_grid))
      f = 0.0_dp
      if (kappa1 > 0.0_dp) then
         cum_k = tt**alpha/gamma(alpha + 1.0_dp)
         denom = 1.0_dp + 0.5_dp*kappa1*c1(1)
         do i = 1, n_grid
            conv = 0.0_dp
            do k = 0, i - 2
               conv = conv + c1(i - 1 - k + 1)*0.5_dp*(f(k) + f(k + 1))
            end do
            f(i) = kappa1*(cum_k(i + 1) - conv - 0.5_dp*c1(1)*f(i - 1))/denom
         end do
         g1 = (f(1:n_grid) - f(0:n_grid - 1))/kappa1
      else
         g1 = c1
      end if
      m = theta + (sigma0 - theta)*(1.0_dp - f)
      g2 = c2*(g1/c1)**2
      vden = 1.0_dp - 0.5_dp*vartheta**2*g2(1)
      if (.not. is_finite(vden) .or. vden <= 0.0_dp) error stop 'n_grid is too small for a positive variance solve'
      allocate (v(0:n_grid))
      v(0) = sigma0**2
      do i = 1, n_grid
         conv = 0.0_dp
         do k = 0, i - 2
            conv = conv + g2(i - 1 - k + 1)*0.5_dp*(v(k) + v(k + 1))
         end do
         v(i) = (m(i + 1)**2 + vartheta**2*(conv + 0.5_dp*g2(1)*v(i - 1)))/vden
      end do
      vbar = 0.5_dp*(v(0:n_grid - 1) + v(1:n_grid))
      m3(MOMENT_MEAN) = m(n_grid + 1)
      m3(MOMENT_LEVEL) = sqrt(sum(vbar)*dt/maturity)
      m3(MOMENT_LEVERAGE) = dot_product(g1(n_grid:1:-1), vbar)
   end subroutine fractional_moments_on_grid

   !> fractional-kernel moments (moment, maturity) with Richardson extrapolation over n, 2n, 4n cells
   function fractional_moment_targets(hurst, sigma0, theta, kappa1, vartheta, maturities, n_grid) result(out)
      real(dp), intent(in) :: hurst, sigma0, theta, kappa1, vartheta
      real(dp), intent(in), optional :: maturities(:)
      integer, intent(in), optional :: n_grid
      real(dp), allocatable :: out(:, :)
      real(dp), allocatable :: mats(:)
      real(dp) :: runs(3, 3), e0, e1, e2, d1, d2
      integer :: ng, j, p, key
      if (.not. (0.0_dp < hurst .and. hurst <= 0.5_dp)) error stop 'hurst must be in (0, 0.5]'
      mats = MATURITY_FRACTIONS
      if (present(maturities)) mats = maturities
      ng = 4000
      if (present(n_grid)) ng = n_grid
      if (ng < 1) error stop 'n_grid must be a positive integer'
      call validate_model(sigma0, theta, kappa1, vartheta)
      allocate (out(3, size(mats)))
      do j = 1, size(mats)
         do p = 0, 2
            call fractional_moments_on_grid(hurst, sigma0, theta, kappa1, vartheta, mats(j), ng*2**p, runs(:, p + 1))
         end do
         do key = 1, 3
            e0 = runs(key, 1); e1 = runs(key, 2); e2 = runs(key, 3)
            d1 = e1 - e0; d2 = e2 - e1
            if (abs(d2) < 1e-14_dp .or. d1*d2 <= 0.0_dp .or. abs(d2) >= abs(d1)) then
               out(key, j) = e2
            else
               out(key, j) = e2 + d2/(d1/d2 - 1.0_dp)
            end if
         end do
      end do
      if (.not. all(is_finite(out)) .or. any(out < 0.0_dp)) error stop 'fractional moment targets are nonfinite or negative'
   end function fractional_moment_targets

   subroutine validate_model(sigma0, theta, kappa1, vartheta)
      real(dp), intent(in) :: sigma0, theta, kappa1, vartheta
      if (.not. all(is_finite([sigma0, theta, kappa1, vartheta])) .or. sigma0 <= 0.0_dp .or. theta < 0.0_dp .or. &
          kappa1 < 0.0_dp .or. vartheta < 0.0_dp) error stop 'model parameters must be finite, sigma0 positive, others nonnegative'
   end subroutine validate_model

   !> exact moments of K^N by the matrix exponential of the linear moment system;
   !> ok is false if they are non-finite or negative
   subroutine markov_moment_targets(nodes, weights, sigma0, theta, kappa1, vartheta, maturities, out, ok)
      real(dp), intent(in) :: nodes(:), weights(:), sigma0, theta, kappa1, vartheta, maturities(:)
      real(dp), allocatable, intent(out) :: out(:, :)
      logical, intent(out) :: ok
      real(dp), allocatable :: a_mat(:, :), a_vec(:), e2(:), gen(:, :), z(:), ex(:, :)
      integer :: n, dim, i_i, i_c, r, c, row, j
      n = size(nodes)
      allocate (a_mat(n, n), a_vec(n))
      do c = 1, n
         a_mat(:, c) = kappa1*weights(c)
         a_mat(c, c) = a_mat(c, c) + nodes(c)
      end do
      a_vec = kappa1*(theta - sigma0)
      i_i = n + n*n + 1
      i_c = i_i + n + 1
      dim = i_c
      allocate (e2(dim), gen(dim, dim))
      e2 = 0.0_dp
      e2(1:n) = 2.0_dp*sigma0*weights
      do r = 1, n
         e2(n + (r - 1)*n + 1:n + r*n) = weights(r)*weights
      end do
      e2(i_c) = sigma0**2
      gen = 0.0_dp
      gen(1:n, 1:n) = -a_mat
      gen(1:n, i_c) = a_vec
      do r = 1, n
         do c = 1, n
            row = n + (r - 1)*n + c
            ! -(kron(A, I) + kron(I, A)) on row-major vec P
            gen(row, n + (r - 1)*n + 1:n + r*n) = gen(row, n + (r - 1)*n + 1:n + r*n) - a_mat(c, :)
            do j = 1, n
               gen(row, n + (j - 1)*n + c) = gen(row, n + (j - 1)*n + c) - a_mat(r, j)
            end do
            gen(row, c) = gen(row, c) + a_vec(r)
            gen(row, r) = gen(row, r) + a_vec(c)
            gen(row, :) = gen(row, :) + vartheta**2*e2
         end do
      end do
      gen(i_i, :) = e2
      gen(i_i + 1:i_i + n, i_i + 1:i_i + n) = -a_mat
      do r = 1, n
         gen(i_i + r, :) = gen(i_i + r, :) + e2
      end do
      allocate (out(3, size(maturities)))
      do j = 1, size(maturities)
         ex = expm(gen*maturities(j))
         z = ex(:, i_c)
         out(MOMENT_MEAN, j) = sigma0 + dot_product(weights, z(1:n))
         out(MOMENT_LEVEL, j) = sqrt(max(z(i_i), -1.0_dp)/maturities(j))
         if (z(i_i) < 0.0_dp) out(MOMENT_LEVEL, j) = -1.0_dp
         out(MOMENT_LEVERAGE, j) = dot_product(weights, z(i_i + 1:i_i + n))
      end do
      ok = all(is_finite(out)) .and. all(out >= 0.0_dp)
   end subroutine markov_moment_targets

   !> sum of squared relative moment errors of K^N over parameter sets (columns of params);
   !> targets(moment, maturity, set); 1e6 for non-finite moments; w_bar_max <= 0: no penalty
   real(dp) function kernel_moment_loss(nodes, weights, params, maturities, targets, w_bar_max) result(total)
      real(dp), intent(in) :: nodes(:), weights(:), params(:, :), maturities(:), targets(:, :, :), w_bar_max
      real(dp), allocatable :: got(:, :)
      logical :: ok
      integer :: s
      total = 0.0_dp
      if (w_bar_max > 0.0_dp) total = total + 1e3_dp*max(sum(weights)/w_bar_max - 1.0_dp, 0.0_dp)**2
      do s = 1, size(params, 2)
         call markov_moment_targets(nodes, weights, params(1, s), params(2, s), params(3, s), params(4, s), maturities, got, ok)
         if (.not. ok) then
            total = 1e6_dp
            return
         end if
         total = total + sum((got/targets(:, :, s) - 1.0_dp)**2)
      end do
      if (.not. is_finite(total)) total = 1e6_dp
   end function kernel_moment_loss

   !> fit (nodes, weights) of K^N to the fractional moments by differential evolution in
   !> (log nodes, log weights), seeded with the European rule, then Nelder-Mead polish
   subroutine fit_kernel_to_moments(hurst, n_nodes, nodes, weights, maturities, fit_params, w_bar_max, x_max, seed, &
                                    loss_value)
      real(dp), intent(in) :: hurst
      integer, intent(in) :: n_nodes
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      real(dp), intent(in), optional :: maturities(:), fit_params(:, :), w_bar_max, x_max
      integer, intent(in), optional :: seed
      real(dp), intent(out), optional :: loss_value
      real(dp), allocatable :: mats(:), prm(:, :), targets(:, :, :), lo(:), hi(:), pop(:, :), cost(:), trial(:), xe(:), we(:)
      real(dp), allocatable :: best(:)
      real(dp) :: wmax, xmax, horizon, f, cr, tc
      type(rng_t) :: rng
      integer :: s, d, np_, i, j, gen, r1, r2, r3, jr, sd, ib
      mats = MATURITY_FRACTIONS
      if (present(maturities)) mats = maturities
      prm = DEFAULT_FIT_PARAMS
      if (present(fit_params)) prm = fit_params
      wmax = -1.0_dp
      if (present(w_bar_max)) wmax = w_bar_max
      xmax = 360.0_dp
      if (present(x_max)) xmax = x_max
      sd = 1
      if (present(seed)) sd = seed
      if (.not. (0.0_dp < hurst .and. hurst < 0.5_dp)) error stop 'hurst must be in (0, 0.5) for a kernel fit'
      allocate (targets(3, size(mats), size(prm, 2)))
      do s = 1, size(prm, 2)
         targets(:, :, s) = fractional_moment_targets(hurst, prm(1, s), prm(2, s), prm(3, s), prm(4, s), mats)
      end do
      d = 2*n_nodes
      horizon = maxval(mats)
      lo = [(log(1e-3_dp/horizon), i = 1, n_nodes), (log(1e-3_dp), i = 1, n_nodes)]
      hi = [(log(xmax), i = 1, n_nodes), (log(3e2_dp), i = 1, n_nodes)]
      call european_rule(hurst, n_nodes, horizon, xe, we)
      if (wmax > 0.0_dp) we = we*min(1.0_dp, wmax/sum(we))
      np_ = 30*n_nodes
      allocate (pop(d, np_), cost(np_))
      pop(:, 1) = [log(min(max(xe, exp(lo(1))), xmax)), log(min(max(we, 1e-3_dp), 3e2_dp))]
      call rng%seed(sd)
      do i = 2, np_
         do j = 1, d
            pop(j, i) = lo(j) + (hi(j) - lo(j))*rng%uniform()
         end do
      end do
      do i = 1, np_
         cost(i) = loss(pop(:, i))
      end do
      cr = 0.7_dp
      allocate (trial(d))
      do gen = 1, 400
         ib = minloc(cost, 1)
         do i = 1, np_
            f = 0.5_dp + 0.5_dp*rng%uniform()
            do
               r1 = 1 + int(rng%uniform()*np_); if (r1 /= i) exit
            end do
            do
               r2 = 1 + int(rng%uniform()*np_); if (r2 /= i .and. r2 /= r1) exit
            end do
            do
               r3 = 1 + int(rng%uniform()*np_); if (r3 /= i .and. r3 /= r1 .and. r3 /= r2) exit
            end do
            jr = 1 + int(rng%uniform()*d)
            do j = 1, d
               if (rng%uniform() < cr .or. j == jr) then
                  trial(j) = pop(j, r1) + f*(pop(j, r2) - pop(j, r3))
               else
                  trial(j) = pop(j, i)
               end if
            end do
            trial = min(max(trial, lo), hi)
            tc = loss(trial)
            if (tc <= cost(i)) then
               pop(:, i) = trial
               cost(i) = tc
            end if
         end do
         if (maxval(cost) - minval(cost) <= 1e-10_dp*abs(sum(cost)/np_)) exit
      end do
      best = pop(:, minloc(cost, 1))
      call nelder_mead(best, lo, hi, 4000)
      nodes = exp(best(1:n_nodes))
      weights = exp(best(n_nodes + 1:))
      if (loss(best) >= 1e6_dp) error stop 'kernel fit did not find a finite moment solution below the failure penalty'
      if (wmax > 0.0_dp .and. sum(weights) > wmax*(1.0_dp + 1e-12_dp)) error stop 'kernel fit exceeds requested weight cap'
      if (present(loss_value)) loss_value = loss(best)
      block
         integer, allocatable :: p(:)
         p = sort_index(nodes)
         nodes = nodes(p)
         weights = weights(p)
      end block
   contains
      real(dp) function loss(z)
         real(dp), intent(in) :: z(:)
         loss = kernel_moment_loss(exp(z(1:n_nodes)), exp(z(n_nodes + 1:)), prm, mats, targets, wmax)
      end function loss

      !> bounded Nelder-Mead polish (simplex projected into the box)
      subroutine nelder_mead(x, lb, ub, max_eval)
         real(dp), intent(inout) :: x(:)
         real(dp), intent(in) :: lb(:), ub(:)
         integer, intent(in) :: max_eval
         real(dp) :: simplex(size(x), size(x) + 1), fs(size(x) + 1), cen(size(x)), xr(size(x)), xe(size(x)), xc(size(x))
         real(dp) :: fr, fe, fc
         integer :: n, k, evals, worst, bestk, it
         integer, allocatable :: order(:)
         n = size(x)
         simplex(:, 1) = x
         do k = 1, n
            simplex(:, k + 1) = x
            simplex(k, k + 1) = min(max(x(k) + 0.05_dp*max(abs(x(k)), 0.1_dp), lb(k)), ub(k))
         end do
         do k = 1, n + 1
            fs(k) = loss(simplex(:, k))
         end do
         evals = n + 1
         do it = 1, max_eval
            order = sort_index(fs)
            simplex = simplex(:, order)
            fs = fs(order)
            if (abs(fs(n + 1) - fs(1)) <= 1e-12_dp*max(1.0_dp, abs(fs(1))) .or. evals >= max_eval) exit
            worst = n + 1
            bestk = 1
            cen = sum(simplex(:, 1:n), dim=2)/n
            xr = min(max(cen + (cen - simplex(:, worst)), lb), ub)
            fr = loss(xr); evals = evals + 1
            if (fr < fs(bestk)) then
               xe = min(max(cen + 2.0_dp*(cen - simplex(:, worst)), lb), ub)
               fe = loss(xe); evals = evals + 1
               if (fe < fr) then
                  simplex(:, worst) = xe; fs(worst) = fe
               else
                  simplex(:, worst) = xr; fs(worst) = fr
               end if
            else if (fr < fs(n)) then
               simplex(:, worst) = xr; fs(worst) = fr
            else
               xc = cen + 0.5_dp*(simplex(:, worst) - cen)
               fc = loss(xc); evals = evals + 1
               if (fc < fs(worst)) then
                  simplex(:, worst) = xc; fs(worst) = fc
               else
                  do k = 2, n + 1
                     simplex(:, k) = simplex(:, 1) + 0.5_dp*(simplex(:, k) - simplex(:, 1))
                     fs(k) = loss(simplex(:, k)); evals = evals + 1
                  end do
               end if
            end if
         end do
         x = simplex(:, minloc(fs, 1))
      end subroutine nelder_mead
   end subroutine fit_kernel_to_moments

   !> percent errors of int K^N and int (K^N)^2 on [0, horizon] against the fractional kernel
   subroutine kernel_mass_errors(nodes, weights, hurst, horizon, e1, e2)
      real(dp), intent(in) :: nodes(:), weights(:), hurst, horizon
      real(dp), intent(out) :: e1, e2
      real(dp) :: alpha, mass1, mass2, s
      integer :: i, j
      alpha = hurst + 0.5_dp
      mass1 = 0.0_dp
      do i = 1, size(nodes)
         if (nodes(i) > 0.0_dp) then
            mass1 = mass1 + weights(i)*(-expm1_(-nodes(i)*horizon))/nodes(i)
         else
            mass1 = mass1 + weights(i)*horizon
         end if
      end do
      mass2 = 0.0_dp
      do i = 1, size(nodes)
         do j = 1, size(nodes)
            s = nodes(i) + nodes(j)
            if (s > 0.0_dp) then
               mass2 = mass2 + weights(i)*weights(j)*(-expm1_(-s*horizon))/s
            else
               mass2 = mass2 + weights(i)*weights(j)*horizon
            end if
         end do
      end do
      e1 = 100.0_dp*(mass1/(horizon**alpha/gamma(alpha + 1.0_dp)) - 1.0_dp)
      e2 = 100.0_dp*(mass2/(horizon**(2.0_dp*hurst)/(2.0_dp*hurst*gamma(alpha)**2)) - 1.0_dp)
   end subroutine kernel_mass_errors

   pure real(dp) function expm1_(x)
      real(dp), intent(in) :: x
      real(dp) :: u
      u = exp(x)
      if (u == 1.0_dp) then
         expm1_ = x
      else if (u - 1.0_dp == -1.0_dp) then
         expm1_ = -1.0_dp
      else
         expm1_ = (u - 1.0_dp)*x/log(u)
      end if
   end function expm1_

   !> largest split-step time step with w_bar vartheta sqrt(h) <= constant
   real(dp) function max_time_step(w_bar, vartheta, constant)
      real(dp), intent(in) :: w_bar, vartheta
      real(dp), intent(in), optional :: constant
      real(dp) :: c
      c = STEP_RULE_CONSTANT
      if (present(constant)) c = constant
      if (w_bar <= 0.0_dp .or. vartheta <= 0.0_dp .or. c <= 0.0_dp) error stop 'max_time_step needs positive inputs'
      max_time_step = (c/(w_bar*vartheta))**2
   end function max_time_step

   !> largest w_bar with w_bar vartheta sqrt(h) <= constant
   real(dp) function max_weight_sum(vartheta, time_step, constant)
      real(dp), intent(in) :: vartheta, time_step
      real(dp), intent(in), optional :: constant
      real(dp) :: c
      c = STEP_RULE_CONSTANT
      if (present(constant)) c = constant
      if (vartheta <= 0.0_dp .or. time_step <= 0.0_dp .or. c <= 0.0_dp) error stop 'max_weight_sum needs positive inputs'
      max_weight_sum = c/(vartheta*sqrt(time_step))
   end function max_weight_sum

   ! ---------------------------------------------------------------- constrained positive fit

   subroutine decode_kernel(z, n, node_min, node_cap, weight_floor, weight_cap, nodes, weights)
      real(dp), intent(in) :: z(:), node_min, node_cap, weight_floor, weight_cap
      integer, intent(in) :: n
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      real(dp) :: p(n + 1), available, m
      nodes = exp(log(node_min) + log(node_cap/node_min)/(1.0_dp + exp(-z(1:n))))
      p = [z(n + 1:2*n), 0.0_dp]
      m = maxval(p)
      p = exp(p - m)
      p = p/sum(p)
      available = (weight_cap - n*weight_floor)*(1.0_dp - 16.0_dp*epsilon(1.0_dp))
      weights = weight_floor + available*p(1:n)
   end subroutine decode_kernel

   function constrained_residual(self, x) result(r)
      class(constrained_residual_t), intent(inout) :: self
      real(dp), intent(in) :: x(:)
      real(dp), allocatable :: r(:), nodes(:), weights(:), got(:, :)
      logical :: ok
      integer :: s, m
      self%calls = self%calls + 1
      call decode_kernel(x, self%n_nodes, self%node_min, self%node_cap, self%weight_floor, self%weight_cap, nodes, weights)
      m = 3*size(self%times)
      allocate (r(m*size(self%params, 2)))
      do s = 1, size(self%params, 2)
         call markov_moment_targets(nodes, weights, self%params(1, s), self%params(2, s), self%params(3, s), &
                                    self%params(4, s), self%times, got, ok)
         if (.not. ok) then
            self%failures = self%failures + 1
            r = 1e6_dp
            return
         end if
         r((s - 1)*m + 1:s*m) = reshape(transpose(got/self%targets(:, :, s) - 1.0_dp), [m])
      end do
   end function constrained_residual

   !> fit a strictly positive kernel under hard node and total-weight caps (fit_positive_kernel)
   function fit_positive_kernel(hurst, n_nodes, weight_cap, node_cap, maturities, fit_params, max_nfev, weight_floor, &
                                node_min, tolerance) result(res)
      real(dp), intent(in) :: hurst, weight_cap
      integer, intent(in) :: n_nodes
      real(dp), intent(in), optional :: node_cap, maturities(:), fit_params(:, :), weight_floor, node_min, tolerance
      integer, intent(in), optional :: max_nfev
      type(positive_kernel_fit_t) :: res
      type(constrained_residual_t) :: fn
      type(least_squares_result_t) :: opt
      real(dp), allocatable :: seed_nodes(:), seed_weights(:), initial(:), p(:), nodes(:), weights(:)
      real(dp) :: ncap, wfloor, nmin, tol, lower, upper, available, slack
      integer :: nfev, s, i
      integer, allocatable :: order(:)
      ncap = 360.0_dp; wfloor = 1e-3_dp; tol = 1e-7_dp; nfev = 80
      if (present(node_cap)) ncap = node_cap
      if (present(weight_floor)) wfloor = weight_floor
      if (present(tolerance)) tol = tolerance
      if (present(max_nfev)) nfev = max_nfev
      fn%times = MATURITY_FRACTIONS
      if (present(maturities)) fn%times = maturities
      fn%params = DEFAULT_FIT_PARAMS
      if (present(fit_params)) fn%params = fit_params
      if (.not. (0.0_dp < hurst .and. hurst <= 0.5_dp)) error stop 'hurst must be finite and in (0, 0.5]'
      if (n_nodes < 1) error stop 'n_nodes must be a positive integer'
      nmin = 1e-3_dp/maxval(fn%times)
      if (present(node_min)) nmin = node_min
      if (hurst == 0.5_dp) then
         if (weight_cap < 1.0_dp .or. wfloor > 1.0_dp) error stop 'classical constant kernel requires weight_floor <= 1 <= weight_cap'
         res%nodes = [0.0_dp]; res%weights = [1.0_dp]
         res%success = .true.; res%status = 'exact_classical'; res%weight_sum = 1.0_dp
         return
      end if
      if (ncap <= nmin .or. weight_cap <= n_nodes*wfloor) error stop 'caps must leave a positive node interval and weight slack'
      allocate (fn%targets(3, size(fn%times), size(fn%params, 2)))
      do s = 1, size(fn%params, 2)
         fn%targets(:, :, s) = fractional_moment_targets(hurst, fn%params(1, s), fn%params(2, s), fn%params(3, s), &
                                                         fn%params(4, s), fn%times)
      end do
      ! spectral seed
      lower = max(nmin*20.0_dp, 0.03_dp); upper = ncap*0.8_dp
      if (nmin < lower .and. lower < upper .and. upper < ncap) then
         if (n_nodes == 1) then
            seed_nodes = [lower]
         else
            seed_nodes = [(exp(log(lower) + log(upper/lower)*real(i - 1, dp)/(n_nodes - 1)), i = 1, n_nodes)]
         end if
      else
         if (n_nodes == 1) then
            p = [0.5_dp]
         else
            p = [(0.15_dp + 0.7_dp*real(i - 1, dp)/(n_nodes - 1), i = 1, n_nodes)]
         end if
         seed_nodes = nmin*exp(log(ncap/nmin)*p)
      end if
      p = seed_nodes**(0.5_dp - hurst)
      p = p/sum(p)
      seed_weights = wfloor + 0.65_dp*(weight_cap - n_nodes*wfloor)*p
      ! encode
      p = log(seed_nodes/nmin)/log(ncap/nmin)
      available = (weight_cap - n_nodes*wfloor)*(1.0_dp - 16.0_dp*epsilon(1.0_dp))
      slack = 1.0_dp - sum((seed_weights - wfloor)/available)
      if (slack <= 0.0_dp) error stop 'seed must leave strictly positive total-weight slack'
      initial = [log(p/(1.0_dp - p)), log((seed_weights - wfloor)/available/slack)]
      fn%n_nodes = n_nodes
      fn%node_min = nmin; fn%node_cap = ncap; fn%weight_floor = wfloor; fn%weight_cap = weight_cap
      opt = least_squares(fn, initial, [(-20.0_dp, i = 1, 2*n_nodes)], [(20.0_dp, i = 1, 2*n_nodes)], tol, tol, tol, nfev)
      call decode_kernel(opt%x, n_nodes, nmin, ncap, wfloor, weight_cap, nodes, weights)
      if (any(nodes < nmin) .or. any(nodes > ncap) .or. any(weights < wfloor) .or. sum(weights) > weight_cap) &
         error stop 'achieved kernel violates a hard node/positive-weight/total-weight constraint'
      order = sort_index(nodes)
      res%nodes = nodes(order)
      res%weights = weights(order)
      res%parameters = opt%x
      res%objective = dot_product(opt%fun, opt%fun)
      res%max_training_relative_error = maxval(abs(opt%fun))
      res%success = opt%success .and. is_finite(res%objective) .and. res%max_training_relative_error < 1e6_dp
      if (res%success) then
         res%status = 'converged'
      else if (opt%status == 0) then
         res%status = 'budget_exhausted_feasible'
      else
         res%status = 'optimizer_failed_feasible'
      end if
      res%solver_status = opt%status
      res%nfev = opt%nfev
      res%calls = fn%calls
      res%numerical_failure_calls = fn%failures
      res%weight_sum = sum(weights)
      res%max_node = maxval(nodes)
   end function fit_positive_kernel

   !> LogSvParams.approximate_kernel: one node near Markov for H in (0.49, 0.5], two for
   !> (0.4, 0.49], three below, by the European rule or the moment fit
   subroutine approximate_kernel(hurst, t, nodes, weights, kernel_rule, w_bar_max)
      real(dp), intent(in) :: hurst, t
      real(dp), allocatable, intent(out) :: nodes(:), weights(:)
      integer, intent(in), optional :: kernel_rule
      real(dp), intent(in), optional :: w_bar_max
      integer :: rule, n
      if (.not. is_finite(t) .or. t <= 0.0_dp) error stop 'kernel horizon T must be finite and positive'
      rule = KERNEL_RULE_EUROPEAN
      if (present(kernel_rule)) rule = kernel_rule
      if (0.49_dp < hurst .and. hurst <= 0.5_dp) then
         nodes = [1e-3_dp]; weights = [1.0_dp]
         return
      else if (0.4_dp < hurst .and. hurst <= 0.49_dp) then
         n = 2
      else
         n = 3
      end if
      if (rule == KERNEL_RULE_MOMENT_FIT) then
         call fit_kernel_to_moments(hurst, n, nodes, weights, t*MATURITY_FRACTIONS, w_bar_max=w_bar_max)
      else
         call european_rule(hurst, n, t, nodes, weights)
      end if
   end subroutine approximate_kernel

end module svm_rough_kernel
