!> Affine expansion of the moment generating function of the LogSV model,
!> Section 4 of Sepp and Rakhmonov (2024).
!>
!> The coefficient vector A(tau) of log E^[m](tau, Y) = sum_k A^(k)(tau) Y^k, with
!> Y = sigma - theta, solves the quadratic ODE system of Eq. (4.14)
!>
!>    A^(k)_tau = A' M^(k) A + (L^(k)(p))' A + H^(k)(p),
!>
!> with entries of Eq. (4.17) (first order, n = 3) and Eq. (4.25) (second order, n = 5).
!> p = 1 is the money-market (spot) measure and p = -1 the inverse measure.
!>
!> Translates stochvolmodels/models/logsv/affine_expansion.py. The numerical path
!> (solve_ivp RK45, or BDF with the analytic Jacobian when is_stiff_solver) is reproduced by
!> svm_ode. The semi-analytic path (is_analytic, solve_analytic_ode_for_a) steps on 260 days
!> a year with the exact flow of the linear part and 10 fixed-point iterations of the
!> quadratic part. Python forms the linear step from an eigendecomposition of L whose first
!> eigenvalue (always the zero eigenvalue of the decoupled A^(0) row) has its integral term
!> zeroed; with L = [0 r; 0 B] this is exp(L dt) and [0 r B^-2 (e^(B dt) - I); 0 B^-1 (e^(B dt) - I)],
!> computed here from the matrix exponential of B dt.
!>
!> Reference: A. Sepp and P. Rakhmonov (2024), Log-normal Stochastic Volatility Model with
!> Quadratic Drift, International Journal of Theoretical and Applied Finance 26(8), 2450003.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_logsv_affine
   use svm_kinds, only: dp, VAR_LOG_RETURN, VAR_Q_VAR, VAR_SIGMA
   use svm_ode, only: ode_system_t, solve_rk45, solve_bdf
   implicit none
   private

   integer, parameter, public :: EXPANSION_FIRST = 1, EXPANSION_SECOND = 2

   !> the coefficient ODE system for one transform point
   type, extends(ode_system_t), public :: affine_ode_t
      integer :: n = 5
      complex(dp), allocatable :: m(:, :, :)   !< M(k, i, j), symmetric in i, j
      complex(dp), allocatable :: l(:, :)      !< L(k, j)
      complex(dp), allocatable :: h(:)         !< H(k)
   contains
      procedure :: rhs => affine_rhs
      procedure :: jacobian => affine_jacobian
   end type affine_ode_t

   public :: get_expansion_n, func_a_ode_quadratic_terms, func_rhs_jac
   public :: solve_ode_for_a, solve_a_ode_grid, get_init_conditions_a, compute_logsv_a_mgf_grid
   public :: solve_analytic_ode_for_a

contains

   !> number of coefficients: 3 at first order (Eq. 4.16), 5 at second (Eq. 4.24)
   pure integer function get_expansion_n(expansion_order) result(n)
      integer, intent(in) :: expansion_order
      if (expansion_order == EXPANSION_FIRST) then
         n = 3
      else
         n = 5
      end if
   end function get_expansion_n

   !> assemble M(k), L(k)(p), H(k)(p) of Eqs. (4.17)/(4.25) with the documented errata
   !> corrections; Fortran indices are the Python indices plus one
   subroutine func_a_ode_quadratic_terms(theta, kappa1, kappa2, beta, volvol, phi, psi, is_spot_measure, &
                                         expansion_order, vol_backbone_eta, m, l, h)
      real(dp), intent(in) :: theta, kappa1, kappa2, beta, volvol
      complex(dp), intent(in) :: phi, psi
      logical, intent(in) :: is_spot_measure
      integer, intent(in) :: expansion_order
      real(dp), intent(in) :: vol_backbone_eta
      complex(dp), allocatable, intent(out) :: m(:, :, :), l(:, :), h(:)
      real(dp) :: theta2, vartheta2, qv, qv2, eta, eta2, lamda, kappa2_p, kappa_p
      complex(dp) :: rhs
      integer :: n
      theta2 = theta*theta
      vartheta2 = beta*beta + volvol*volvol
      qv = theta*vartheta2
      qv2 = theta2*vartheta2
      eta = vol_backbone_eta
      eta2 = eta*eta
      if (is_spot_measure) then
         lamda = 0.0_dp
         kappa2_p = kappa2
         kappa_p = kappa1 + kappa2*theta
      else
         lamda = beta*theta2*eta
         kappa2_p = kappa2 - beta*eta
         kappa_p = kappa1 + kappa2*theta - 2.0_dp*beta*theta*eta
      end if
      n = get_expansion_n(expansion_order)
      allocate (m(n, n, n), l(n, n), h(n))
      m = (0.0_dp, 0.0_dp)
      ! k = 0
      m(1, 2, 2) = 0.5_dp*qv2
      ! k = 1
      m(2, 2, 2) = qv
      m(2, 2, 3) = qv2; m(2, 3, 2) = qv2
      ! k = 2
      m(3, 2, 2) = 0.5_dp*vartheta2
      m(3, 3, 3) = 2.0_dp*qv2
      m(3, 3, 2) = 2.0_dp*qv; m(3, 2, 3) = 2.0_dp*qv
      if (expansion_order == EXPANSION_SECOND) then
         m(3, 2, 4) = 1.5_dp*qv2; m(3, 4, 2) = 1.5_dp*qv2
         m(4, 3, 3) = 4.0_dp*qv
         m(4, 2, 3) = vartheta2; m(4, 3, 2) = vartheta2
         m(4, 2, 4) = 3.0_dp*qv; m(4, 4, 2) = 3.0_dp*qv
         m(4, 2, 5) = 2.0_dp*qv2; m(4, 5, 2) = 2.0_dp*qv2
         m(4, 3, 4) = 3.0_dp*qv2; m(4, 4, 3) = 3.0_dp*qv2

         m(5, 3, 3) = 2.0_dp*vartheta2
         m(5, 4, 4) = 4.5_dp*qv2
         m(5, 2, 4) = 1.5_dp*vartheta2; m(5, 4, 2) = 1.5_dp*vartheta2
         m(5, 2, 5) = 4.0_dp*qv; m(5, 5, 2) = 4.0_dp*qv
         m(5, 3, 4) = 6.0_dp*qv; m(5, 4, 3) = 6.0_dp*qv
         m(5, 3, 5) = 4.0_dp*qv2; m(5, 5, 3) = 4.0_dp*qv2
      end if

      l = (0.0_dp, 0.0_dp)
      l(1, 2) = lamda - theta2*beta*eta*phi
      l(1, 3) = qv2
      l(2, 2) = -kappa_p - 2.0_dp*theta*beta*eta*phi
      l(2, 3) = 2.0_dp*(lamda + qv - theta2*beta*eta*phi)
      l(3, 2) = -kappa2_p - beta*eta*phi
      l(3, 3) = vartheta2 - 2.0_dp*kappa_p - 4.0_dp*theta*beta*eta*phi
      if (expansion_order == EXPANSION_SECOND) then
         l(2, 4) = 3.0_dp*qv2
         l(3, 4) = 3.0_dp*(lamda + 2.0_dp*qv - theta2*beta*eta*phi)
         l(3, 5) = 6.0_dp*qv2
         l(4, 3) = -2.0_dp*(kappa2_p + beta*eta*phi)
         l(4, 4) = 3.0_dp*(vartheta2 - kappa_p - 2.0_dp*theta*beta*eta*phi)
         l(4, 5) = 4.0_dp*(lamda + 3.0_dp*qv - theta2*beta*eta*phi)
         l(5, 4) = -3.0_dp*(kappa2_p + beta*eta*phi)
         l(5, 5) = 2.0_dp*(3.0_dp*vartheta2 - 2.0_dp*kappa_p - 4.0_dp*theta*beta*eta*phi)
      end if

      if (is_spot_measure) then
         rhs = phi*(phi + 1.0_dp) - 2.0_dp*psi
      else
         rhs = phi*(phi - 1.0_dp) - 2.0_dp*psi
      end if
      h = (0.0_dp, 0.0_dp)
      h(1) = 0.5_dp*theta2*eta2*rhs
      h(2) = theta*eta2*rhs
      h(3) = 0.5_dp*eta2*rhs
   end subroutine func_a_ode_quadratic_terms

   !> right-hand side of Eq. (4.14): quadratic(k) = A' M(k) A, plus L A + H
   subroutine affine_rhs(self, t, y, dydt)
      class(affine_ode_t), intent(inout) :: self
      real(dp), intent(in) :: t   !< unused: the system is autonomous
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: dydt(:)
      integer :: k
      do k = 1, self%n
         dydt(k) = sum(y*matmul(self%m(k, :, :), y))  ! y^T M(k) y
      end do
      dydt = dydt + matmul(self%l, y) + self%h
   end subroutine affine_rhs

   !> Jacobian of the right-hand side with respect to A
   function func_rhs_jac(sys, y) result(jac)
      type(affine_ode_t), intent(in) :: sys
      complex(dp), intent(in) :: y(:)
      complex(dp) :: jac(size(y), size(y))
      integer :: k
      do k = 1, sys%n
         jac(k, :) = 2.0_dp*matmul(sys%m(k, :, :), y)
      end do
      jac = jac + sys%l
   end function func_rhs_jac

   subroutine affine_jacobian(self, t, y, jac)
      class(affine_ode_t), intent(inout) :: self
      real(dp), intent(in) :: t
      complex(dp), intent(in) :: y(:)
      complex(dp), intent(out) :: jac(:, :)
      jac = func_rhs_jac(self, y)
   end subroutine affine_jacobian

   !> integrate the coefficient ODEs over [0, ttm] for one (phi, psi) from a_t0 by RK45, or
   !> by BDF with the analytic Jacobian when is_stiff_solver; ok is false if integration fails
   function solve_ode_for_a(ttm, theta, kappa1, kappa2, beta, volvol, phi, psi, is_spot_measure, a_t0, &
                            expansion_order, vol_backbone_eta, ok, is_stiff_solver) result(a)
      real(dp), intent(in) :: ttm, theta, kappa1, kappa2, beta, volvol
      complex(dp), intent(in) :: phi, psi
      logical, intent(in) :: is_spot_measure
      complex(dp), intent(in) :: a_t0(:)
      integer, intent(in) :: expansion_order
      real(dp), intent(in) :: vol_backbone_eta
      logical, intent(out) :: ok
      logical, intent(in), optional :: is_stiff_solver
      complex(dp) :: a(size(a_t0))
      type(affine_ode_t) :: sys
      logical :: stiff
      if (ttm < 0.0_dp) error stop 'ttm must be finite and nonnegative'
      stiff = .false.
      if (present(is_stiff_solver)) stiff = is_stiff_solver
      call func_a_ode_quadratic_terms(theta, kappa1, kappa2, beta, volvol, phi, psi, is_spot_measure, &
                                      expansion_order, vol_backbone_eta, sys%m, sys%l, sys%h)
      sys%n = get_expansion_n(expansion_order)
      if (size(a_t0) /= sys%n) error stop 'a_t0 must contain one coefficient per expansion term'
      a = a_t0
      if (stiff) then
         call solve_bdf(sys, 0.0_dp, ttm, a, ok)
      else
         call solve_rk45(sys, 0.0_dp, ttm, a, ok)
      end if
   end function solve_ode_for_a

   !> complex matrix exponential by scaling, Taylor series and squaring
   function expm_c(a) result(e)
      complex(dp), intent(in) :: a(:, :)
      complex(dp) :: e(size(a, 1), size(a, 1)), term(size(a, 1), size(a, 1)), x(size(a, 1), size(a, 1))
      real(dp) :: nrm
      integer :: s, k, i, n
      n = size(a, 1)
      nrm = maxval(sum(abs(a), dim=2))
      s = 0
      if (nrm > 0.5_dp) s = ceiling(log(nrm/0.5_dp)/log(2.0_dp))
      x = a/2.0_dp**s
      e = (0.0_dp, 0.0_dp)
      term = (0.0_dp, 0.0_dp)
      do i = 1, n
         e(i, i) = 1.0_dp
         term(i, i) = 1.0_dp
      end do
      do k = 1, 30
         term = matmul(term, x)/real(k, dp)
         e = e + term
         if (maxval(abs(term)) <= epsilon(1.0_dp)*maxval(abs(e))*1e-2_dp) exit
      end do
      do k = 1, s
         e = matmul(e, e)
      end do
   end function expm_c

   !> inverse of a small complex matrix by Gauss-Jordan elimination with partial pivoting
   function inverse_c(a) result(b)
      complex(dp), intent(in) :: a(:, :)
      complex(dp) :: b(size(a, 1), size(a, 1)), m(size(a, 1), 2*size(a, 1)), row(2*size(a, 1)), f
      integer :: n, k, p, i
      n = size(a, 1)
      m = (0.0_dp, 0.0_dp)
      m(:, 1:n) = a
      do i = 1, n
         m(i, n + i) = 1.0_dp
      end do
      do k = 1, n
         p = k - 1 + maxloc(abs(m(k:n, k)), 1)
         if (p /= k) then
            row = m(k, :); m(k, :) = m(p, :); m(p, :) = row
         end if
         if (m(k, k) == (0.0_dp, 0.0_dp)) error stop 'inverse_c: singular matrix'
         m(k, :) = m(k, :)/m(k, k)
         do i = 1, n
            if (i == k) cycle
            f = m(i, k)
            m(i, :) = m(i, :) - f*m(k, :)
         end do
      end do
      b = m(:, n + 1:)
   end function inverse_c

   !> semi-analytic coefficients for one (phi, psi): daily steps (year_days a year) with the
   !> exact linear flow and 10 fixed-point iterations of the quadratic part (flat backbone)
   function solve_analytic_ode_for_a(ttm, theta, kappa1, kappa2, beta, volvol, phi, psi, is_spot_measure, a_t0, &
                                     expansion_order, year_days) result(a)
      real(dp), intent(in) :: ttm, theta, kappa1, kappa2, beta, volvol
      complex(dp), intent(in) :: phi, psi
      logical, intent(in) :: is_spot_measure
      complex(dp), intent(in) :: a_t0(:)
      integer, intent(in) :: expansion_order
      integer, intent(in), optional :: year_days
      complex(dp) :: a(size(a_t0))
      complex(dp), allocatable :: m(:, :, :), l(:, :), h(:)
      complex(dp), allocatable :: v_lambda(:, :), m_rhs(:, :), eb(:, :), binv(:, :), r(:, :), g(:, :)
      complex(dp) :: quadratic(size(a_t0)), a_fp(size(a_t0)), rhs(size(a_t0)), mh(size(a_t0))
      real(dp) :: dt
      integer :: n, nb_steps, step, it, k, yd
      yd = 260
      if (present(year_days)) yd = year_days
      call func_a_ode_quadratic_terms(theta, kappa1, kappa2, beta, volvol, phi, psi, is_spot_measure, &
                                      expansion_order, 1.0_dp, m, l, h)
      n = size(h)
      if (size(a_t0) /= n) error stop 'a_t0 must contain one coefficient per expansion term'
      nb_steps = ceiling(real(yd, dp)*ttm)
      a = a_t0
      if (nb_steps == 0) return
      dt = ttm/real(nb_steps, dp)
      ! L = [0 r; 0 B]: linear flow and its integral without the zero-eigenvalue component
      eb = expm_c(l(2:n, 2:n)*dt)
      binv = inverse_c(l(2:n, 2:n))
      g = matmul(binv, eb - identity(n - 1))       ! B^-1 (e^(B dt) - I)
      r = l(1:1, 2:n)
      allocate (v_lambda(n, n), m_rhs(n, n))
      v_lambda = (0.0_dp, 0.0_dp)
      v_lambda(1, 1) = 1.0_dp
      v_lambda(1, 2:n) = reshape(matmul(r, g), [n - 1])
      v_lambda(2:n, 2:n) = eb
      m_rhs = (0.0_dp, 0.0_dp)
      m_rhs(1, 2:n) = reshape(matmul(matmul(r, binv), g), [n - 1])
      m_rhs(2:n, 2:n) = g
      mh = matmul(m_rhs, h)
      do step = 1, nb_steps
         a_fp = a
         do it = 1, 10
            do k = 1, n
               quadratic(k) = sum(a_fp*matmul(m(k, :, :), a_fp))
            end do
            rhs = mh + quadratic*dt
            rhs(1) = (h(1) + quadratic(1))*dt
            a_fp = matmul(v_lambda, a) + rhs
         end do
         a = a_fp
      end do
   contains
      function identity(k) result(i_)
         integer, intent(in) :: k
         complex(dp) :: i_(k, k)
         integer :: j
         i_ = (0.0_dp, 0.0_dp)
         do j = 1, k
            i_(j, j) = 1.0_dp
         end do
      end function identity
   end function solve_analytic_ode_for_a

   !> solve_ode_for_a across the transform grid; a_t0(i, :) is the initial state at node i
   subroutine solve_a_ode_grid(phi_grid, psi_grid, ttm, theta, kappa1, kappa2, beta, volvol, is_spot_measure, &
                               a_t0, expansion_order, vol_backbone_eta, a_t1, ok, is_stiff_solver, is_analytic)
      complex(dp), intent(in) :: phi_grid(:), psi_grid(:)
      real(dp), intent(in) :: ttm, theta, kappa1, kappa2, beta, volvol
      logical, intent(in) :: is_spot_measure
      complex(dp), intent(in) :: a_t0(:, :)
      integer, intent(in) :: expansion_order
      real(dp), intent(in) :: vol_backbone_eta
      complex(dp), intent(out) :: a_t1(:, :)
      logical, intent(out) :: ok
      logical, intent(in), optional :: is_stiff_solver, is_analytic
      integer :: i
      logical :: ok_i, stiff, analytic
      stiff = .false.; analytic = .false.
      if (present(is_stiff_solver)) stiff = is_stiff_solver
      if (present(is_analytic)) analytic = is_analytic
      if (analytic .and. vol_backbone_eta /= 1.0_dp) error stop 'The LogSV semi-analytic path requires vol_backbone_eta=1'
      ok = .true.
      ! nodes are independent; build with -fopenmp to integrate them in parallel
      !$omp parallel do private(ok_i) reduction(.and.:ok) schedule(dynamic, 16)
      do i = 1, size(phi_grid)
         if (analytic) then
            a_t1(i, :) = solve_analytic_ode_for_a(ttm, theta, kappa1, kappa2, beta, volvol, phi_grid(i), psi_grid(i), &
                                                  is_spot_measure, a_t0(i, :), expansion_order)
            ok_i = .true.
         else
            a_t1(i, :) = solve_ode_for_a(ttm, theta, kappa1, kappa2, beta, volvol, phi_grid(i), psi_grid(i), &
                                         is_spot_measure, a_t0(i, :), expansion_order, vol_backbone_eta, ok_i, stiff)
         end if
         ok = ok .and. ok_i
      end do
      !$omp end parallel do
   end subroutine solve_a_ode_grid

   !> initial coefficients A(0) = (0, -Theta, 0, ...): zero except for the volatility transform
   function get_init_conditions_a(phi_grid, psi_grid, theta_grid, n_terms, variable_type) result(a)
      complex(dp), intent(in) :: phi_grid(:), psi_grid(:), theta_grid(:)
      integer, intent(in) :: n_terms, variable_type
      complex(dp), allocatable :: a(:, :)
      select case (variable_type)
      case (VAR_LOG_RETURN)
         allocate (a(size(phi_grid), n_terms))
         a = (0.0_dp, 0.0_dp)
      case (VAR_Q_VAR)
         allocate (a(size(psi_grid), n_terms))
         a = (0.0_dp, 0.0_dp)
      case (VAR_SIGMA)
         allocate (a(size(theta_grid), n_terms))
         a = (0.0_dp, 0.0_dp)
         a(:, 2) = -theta_grid
      case default
         error stop 'get_init_conditions_a: unknown variable type'
      end select
   end function get_init_conditions_a

   !> coefficients A(ttm) on the grid and log E^[m](ttm, Y) = sum_k A^(k) Y^k, Y = sigma0 - theta
   subroutine compute_logsv_a_mgf_grid(ttm, phi_grid, psi_grid, theta_grid, sigma0, theta, kappa1, kappa2, &
                                       beta, volvol, a_t1, log_mgf, variable_type, expansion_order, a_t0, &
                                       is_spot_measure, vol_backbone_eta, ok, is_stiff_solver, is_analytic)
      real(dp), intent(in) :: ttm
      complex(dp), intent(in) :: phi_grid(:), psi_grid(:), theta_grid(:)
      real(dp), intent(in) :: sigma0, theta, kappa1, kappa2, beta, volvol
      complex(dp), allocatable, intent(out) :: a_t1(:, :), log_mgf(:)
      integer, intent(in), optional :: variable_type, expansion_order
      complex(dp), intent(in), optional :: a_t0(:, :)
      logical, intent(in), optional :: is_spot_measure
      real(dp), intent(in), optional :: vol_backbone_eta
      logical, intent(out), optional :: ok
      logical, intent(in), optional :: is_stiff_solver, is_analytic   !< BDF solver; semi-analytic path
      integer :: vt, eo, n, i, k
      logical :: spot, ok_
      real(dp) :: eta, y
      complex(dp), allocatable :: a0(:, :)
      complex(dp) :: basis(5)
      vt = VAR_LOG_RETURN; eo = EXPANSION_SECOND; spot = .true.; eta = 1.0_dp
      if (present(variable_type)) vt = variable_type
      if (present(expansion_order)) eo = expansion_order
      if (present(is_spot_measure)) spot = is_spot_measure
      if (present(vol_backbone_eta)) eta = vol_backbone_eta
      if (ttm < 0.0_dp) error stop 'ttm must be finite and nonnegative'
      n = get_expansion_n(eo)
      if (present(a_t0)) then
         a0 = a_t0
      else
         a0 = get_init_conditions_a(phi_grid, psi_grid, theta_grid, n, vt)
      end if
      allocate (a_t1(size(a0, 1), n), log_mgf(size(a0, 1)))
      call solve_a_ode_grid(phi_grid, psi_grid, ttm, theta, kappa1, kappa2, beta, volvol, spot, a0, eo, eta, &
                            a_t1, ok_, is_stiff_solver, is_analytic)
      y = sigma0 - theta
      do k = 1, n
         basis(k) = cmplx(y**(k - 1), 0.0_dp, dp)
      end do
      do i = 1, size(a_t1, 1)
         log_mgf(i) = sum(a_t1(i, :)*basis(1:n))
      end do
      if (any(log_mgf /= log_mgf)) ok_ = .false.
      if (present(ok)) then
         ok = ok_
      else if (.not. ok_) then
         error stop 'LogSV expansion returned nonfinite coefficients or log MGF'
      end if
   end subroutine compute_logsv_a_mgf_grid

end module svm_logsv_affine
