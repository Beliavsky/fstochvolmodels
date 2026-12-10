!> Correlated local-volatility equity basket: each asset follows a log-forward local-vol
!> marginal on deterministic log-linear native forwards; equity shocks are correlated by a
!> constant matrix; a constant quanto adjustment -sigma_loc fx_vol rho_eq,fx applies to the
!> log drift of assets quoted in another currency than the settlement currency.
!>
!> Translates models/basket/{model,simulation}.py (CorrelatedLocalVolModel, monitoring_grid,
!> simulate_block, iter_path_blocks). The correlation square root uses the eigenvectors of a
!> cyclic Jacobi decomposition, scaled by the square roots of the (floored) eigenvalues.
!> Python spawns numpy PCG64 streams from SeedSequence(seed, spawn_key=(block, level)); this
!> port seeds svm_random streams from (seed, block, level), so paths agree statistically.
!> The dyadic refinement scheme (split increments summing to their parents) is preserved.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_basket
   use svm_kinds, only: dp, is_finite
   use svm_utils, only: interp1, union_sorted, linspace, searchsorted_left
   use svm_random, only: rng_t
   use svm_pde_grids, only: grid1d_t
   use svm_pde_1d, only: pde1d_coefficients_t
   use svm_pde_pricers, only: local_vol_surface_t, local_vol_provider_1d_t, COORD_LOG_FORWARD
   use svm_lsv, only: lsv_mc_config_t, unique_sorted
   implicit none
   private

   !> CorrelatedLocalVolModel; build with new_correlated_local_vol_model
   type, public :: correlated_local_vol_model_t
      character(len=32) :: asof = '', settlement_currency = ''
      character(len=32), allocatable :: asset_ids(:), currencies(:)
      type(local_vol_surface_t), allocatable :: surfaces(:)
      real(dp), allocatable :: curve_times(:), forward_levels(:, :)   !< (curve times, assets)
      real(dp), allocatable :: correlation(:, :), fx_vols(:), equity_fx_correlations(:)
      real(dp), allocatable :: root(:, :)                              !< root root^T = correlation
   contains
      procedure :: spots => bm_spots
      procedure :: log_forwards => bm_log_forwards
      procedure :: marginal_pde_coefficient_provider => bm_marginal_provider
      procedure :: n_assets => bm_n_assets
   end type correlated_local_vol_model_t

   !> native log-forward generator under the settlement money-market measure
   type, extends(local_vol_provider_1d_t), public :: quanto_provider_1d_t
      real(dp) :: fx_loading = 0.0_dp
   contains
      procedure :: evaluate => quanto_evaluate
   end type quanto_provider_1d_t

   !> one block of basket paths (ModelPaths of the Python simulation)
   type, public :: basket_paths_t
      real(dp), allocatable :: observation_times(:)
      real(dp), allocatable :: assets(:, :, :)               !< (paths, times, assets)
      real(dp), allocatable :: quadratic_variance(:, :, :)   !< (paths, times, assets)
      integer, allocatable :: independent_group_ids(:)
      integer :: block_id = 0, refinement = 0
   end type basket_paths_t

   public :: new_correlated_local_vol_model, symmetric_eigen, monitoring_grid, basket_simulate_block
   public :: basket_simulate_paths, basket_n_path_blocks, basket_path_block

contains

   ! ---------------------------------------------------------------- linear algebra

   !> eigenvalues (ascending) and orthonormal eigenvectors (columns) of a symmetric matrix
   !> by the cyclic Jacobi method
   subroutine symmetric_eigen(a, w, v)
      real(dp), intent(in) :: a(:, :)
      real(dp), allocatable, intent(out) :: w(:), v(:, :)
      real(dp), allocatable :: m(:, :), col(:)
      real(dp) :: off, theta, t, c, s, tau, apq, app, aqq, tmp
      integer :: n, p, q, k, sweep, i, j
      n = size(a, 1)
      m = a
      allocate (v(n, n), w(n))
      v = 0.0_dp
      do k = 1, n
         v(k, k) = 1.0_dp
      end do
      do sweep = 1, 100
         off = 0.0_dp
         do q = 2, n
            off = off + sum(m(1:q - 1, q)**2)
         end do
         if (off <= (epsilon(1.0_dp)*max(1.0_dp, maxval(abs(m))))**2) exit
         do p = 1, n - 1
            do q = p + 1, n
               apq = m(p, q)
               if (apq == 0.0_dp) cycle
               app = m(p, p)
               aqq = m(q, q)
               theta = (aqq - app)/(2.0_dp*apq)
               t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
               c = 1.0_dp/sqrt(t*t + 1.0_dp)
               s = t*c
               tau = s/(1.0_dp + c)
               do k = 1, n
                  if (k == p .or. k == q) cycle
                  tmp = m(k, p)
                  m(k, p) = tmp - s*(m(k, q) + tau*tmp)
                  m(k, q) = m(k, q) + s*(tmp - tau*m(k, q))
                  m(p, k) = m(k, p)
                  m(q, k) = m(k, q)
               end do
               m(p, p) = app - t*apq
               m(q, q) = aqq + t*apq
               m(p, q) = 0.0_dp
               m(q, p) = 0.0_dp
               do k = 1, n
                  tmp = v(k, p)
                  v(k, p) = tmp - s*(v(k, q) + tau*tmp)
                  v(k, q) = v(k, q) + s*(tmp - tau*v(k, q))
               end do
            end do
         end do
      end do
      do k = 1, n
         w(k) = m(k, k)
      end do
      ! sort ascending
      allocate (col(n))
      do i = 2, n
         tmp = w(i)
         col = v(:, i)
         j = i - 1
         do while (j >= 1)
            if (w(j) <= tmp) exit
            w(j + 1) = w(j)
            v(:, j + 1) = v(:, j)
            j = j - 1
         end do
         w(j + 1) = tmp
         v(:, j + 1) = col
      end do
   end subroutine symmetric_eigen

   ! ---------------------------------------------------------------- model

   !> validated model with forward_levels(curve time, asset) including spots at time zero
   function new_correlated_local_vol_model(asof, asset_ids, currencies, settlement_currency, surfaces, curve_times, &
                                           forward_levels, correlation, fx_vols, equity_fx_correlations) result(m)
      character(len=*), intent(in) :: asof, settlement_currency
      character(len=*), intent(in) :: asset_ids(:), currencies(:)
      type(local_vol_surface_t), intent(in) :: surfaces(:)
      real(dp), intent(in) :: curve_times(:), forward_levels(:, :), correlation(:, :), fx_vols(:), equity_fx_correlations(:)
      type(correlated_local_vol_model_t) :: m
      real(dp), allocatable :: w(:), vec(:, :), block(:, :), rho(:), vols(:)
      logical, allocatable :: selected(:)
      integer :: n, i, j, nt
      n = size(asset_ids)
      if (len_trim(asof) == 0 .or. len_trim(settlement_currency) == 0) error stop 'market identifiers and currencies must be explicit'
      if (n == 0 .or. size(currencies) /= n .or. size(surfaces) /= n) &
         error stop 'asset IDs, currencies and surfaces must align uniquely'
      do i = 1, n
         if (len_trim(asset_ids(i)) == 0 .or. len_trim(currencies(i)) == 0) &
            error stop 'market identifiers and currencies must be explicit'
         do j = 1, i - 1
            if (asset_ids(i) == asset_ids(j)) error stop 'asset IDs, currencies and surfaces must align uniquely'
         end do
         if (surfaces(i)%coordinate /= COORD_LOG_FORWARD) error stop 'basket marginals require log-forward LocalVolSurface'
      end do
      nt = size(curve_times)
      if (nt < 2 .or. curve_times(1) /= 0.0_dp .or. any(curve_times(2:) - curve_times(:nt - 1) <= 0.0_dp) .or. &
          size(forward_levels, 1) /= nt .or. size(forward_levels, 2) /= n .or. any(forward_levels <= 0.0_dp)) &
         error stop 'require positive forward levels on increasing times from zero'
      if (size(fx_vols) /= n .or. size(equity_fx_correlations) /= n .or. any(fx_vols < 0.0_dp) .or. &
          any(abs(equity_fx_correlations) > 1.0_dp)) error stop 'invalid equity-FX correlation or FX volatility'
      do i = 1, n
         if (currencies(i) == settlement_currency .and. fx_vols(i) /= 0.0_dp) error stop 'domestic FX volatility must be zero'
      end do
      if (size(correlation, 1) /= n .or. size(correlation, 2) /= n) &
         error stop 'require a symmetric correlation matrix with unit diagonal'
      if (any(abs(correlation - transpose(correlation)) > 1e-12_dp)) &
         error stop 'require a symmetric correlation matrix with unit diagonal'
      do i = 1, n
         if (abs(correlation(i, i) - 1.0_dp) > 1e-12_dp) error stop 'require a symmetric correlation matrix with unit diagonal'
      end do
      call symmetric_eigen(correlation, w, vec)
      if (minval(w) < -1e-12_dp) error stop 'equity correlation must be positive semidefinite'
      allocate (m%root(n, n))
      do j = 1, n
         m%root(:, j) = vec(:, j)*sqrt(max(w(j), 0.0_dp))
      end do
      allocate (selected(n))
      do i = 1, n
         selected = currencies == currencies(i)
         vols = pack(fx_vols, selected)
         if (any(vols /= vols(1))) error stop 'equities in one currency must share its FX volatility'
         rho = pack(equity_fx_correlations, selected)
         block = correlation_block(correlation, selected) - spread(rho, 2, size(rho))*spread(rho, 1, size(rho))
         call symmetric_eigen(block, w, vec)
         if (minval(w) < -1e-12_dp) error stop 'infeasible correlations for shared FX factor'
      end do
      m%asof = asof
      m%settlement_currency = settlement_currency
      m%asset_ids = asset_ids
      m%currencies = currencies
      m%surfaces = surfaces
      m%curve_times = curve_times
      m%forward_levels = forward_levels
      m%correlation = correlation
      m%fx_vols = fx_vols
      m%equity_fx_correlations = equity_fx_correlations
   contains
      function correlation_block(r, sel) result(b)
         real(dp), intent(in) :: r(:, :)
         logical, intent(in) :: sel(:)
         real(dp), allocatable :: b(:, :)
         integer, allocatable :: idx(:)
         integer :: k
         idx = pack([(k, k=1, size(sel))], sel)
         b = r(idx, idx)
      end function correlation_block
   end function new_correlated_local_vol_model

   pure integer function bm_n_assets(self)
      class(correlated_local_vol_model_t), intent(in) :: self
      bm_n_assets = size(self%asset_ids)
   end function bm_n_assets

   !> native asset levels at valuation
   function bm_spots(self) result(s)
      class(correlated_local_vol_model_t), intent(in) :: self
      real(dp), allocatable :: s(:)
      s = self%forward_levels(1, :)
   end function bm_spots

   !> native log forwards (times, assets), linear in time within the curve coverage
   function bm_log_forwards(self, times) result(f)
      class(correlated_local_vol_model_t), intent(in) :: self
      real(dp), intent(in) :: times(:)
      real(dp), allocatable :: f(:, :)
      integer :: i, j
      if (any(times < 0.0_dp) .or. any(times > self%curve_times(size(self%curve_times)))) &
         error stop 'forward curve does not cover observation grid'
      allocate (f(size(times), self%n_assets()))
      do j = 1, self%n_assets()
         do i = 1, size(times)
            f(i, j) = interp1(times(i), self%curve_times, log(self%forward_levels(:, j)))
         end do
      end do
   end function bm_log_forwards

   !> one asset's log-forward generator under the settlement measure, with the quanto
   !> drift -sigma_loc fx_vol rho when the FX loading is nonzero
   function bm_marginal_provider(self, asset_id) result(provider)
      class(correlated_local_vol_model_t), intent(in) :: self
      character(len=*), intent(in) :: asset_id
      type(quanto_provider_1d_t) :: provider
      integer :: idx, i
      idx = 0
      do i = 1, self%n_assets()
         if (self%asset_ids(i) == asset_id) idx = i
      end do
      if (idx == 0) error stop 'unknown basket asset id'
      provider%surface = self%surfaces(idx)
      provider%is_time_dependent = size(self%surfaces(idx)%times) > 1
      provider%fx_loading = self%fx_vols(idx)*self%equity_fx_correlations(idx)
   end function bm_marginal_provider

   subroutine quanto_evaluate(self, time, grid, coefficients)
      class(quanto_provider_1d_t), intent(in) :: self
      real(dp), intent(in) :: time
      type(grid1d_t), intent(in) :: grid
      type(pde1d_coefficients_t), intent(out) :: coefficients
      type(local_vol_provider_1d_t) :: native
      native%surface = self%surface
      call native%evaluate(time, grid, coefficients)
      if (self%fx_loading /= 0.0_dp) &
         coefficients%drift = coefficients%drift - self%fx_loading*sqrt(2.0_dp*coefficients%variance)
   end subroutine quanto_evaluate

   ! ---------------------------------------------------------------- simulation

   !> union of fixings, native forward knots, volatility buckets and an optional regular grid,
   !> dropping candidates within 8 ulps of a required time
   function monitoring_grid(model, fixings, steps_per_year) result(required)
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: fixings(:)
      integer, intent(in), optional :: steps_per_year
      real(dp), allocatable :: required(:), anchors(:), regular(:), cand(:), keep(:)
      real(dp) :: end, tol, distance
      integer :: i, k, pass, idx
      end = maxval(fixings)
      required = unique_sorted(sort_values([0.0_dp, fixings]))
      anchors = model%curve_times
      do i = 1, model%n_assets()
         anchors = [anchors, model%surfaces(i)%times]
      end do
      anchors = unique_sorted(sort_values(anchors))
      if (present(steps_per_year)) then
         regular = [(real(k, dp)/real(steps_per_year, dp), k = 1, ceiling(end*steps_per_year) - 1)]
      else
         allocate (regular(0))
      end if
      tol = 8.0_dp*spacing(max(1.0_dp, end))
      do pass = 1, 2
         if (pass == 1) then
            cand = pack(anchors, anchors > 0.0_dp .and. anchors < end)
         else
            cand = pack(regular, regular > 0.0_dp .and. regular < end)
         end if
         allocate (keep(0))
         do i = 1, size(cand)
            idx = searchsorted_left(required, cand(i))
            distance = min(cand(i) - required(idx - 1), required(idx) - cand(i))
            if (distance > tol) keep = [keep, cand(i)]
         end do
         required = union_sorted(required, keep)
         deallocate (keep)
      end do
   contains
      function sort_values(x) result(y)
         real(dp), intent(in) :: x(:)
         real(dp), allocatable :: y(:)
         real(dp) :: t
         integer :: a, b
         y = x
         do a = 2, size(y)
            t = y(a)
            b = a - 1
            do while (b >= 1)
               if (y(b) <= t) exit
               y(b + 1) = y(b)
               b = b - 1
            end do
            y(b + 1) = t
         end do
      end function sort_values
   end function monitoring_grid

   !> independent normal shocks (size, assets) with antithetic partners in the second half
   subroutine draws(rng, size_, n, antithetic, z)
      type(rng_t), intent(inout) :: rng
      integer, intent(in) :: size_, n
      logical, intent(in) :: antithetic
      real(dp), intent(out) :: z(:, :)
      integer :: j, k, half
      do j = 1, n
         if (antithetic) then
            half = size_/2
            do k = 1, half
               z(k, j) = rng%normal()
            end do
            z(half + 1:size_, j) = -z(1:half, j)
         else
            do k = 1, size_
               z(k, j) = rng%normal()
            end do
         end if
      end do
   end subroutine draws

   !> correlated frozen log-Euler endpoints and cumulative log variance on the monitoring grid
   !> of observation_times, split dyadically refinement times (simulate_block)
   function basket_simulate_block(model, observation_times, config, block_id, size_, refinement, first_group_id) &
      result(res)
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: observation_times(:)
      type(lsv_mc_config_t), intent(in) :: config
      integer, intent(in) :: block_id, size_
      integer, intent(in), optional :: refinement, first_group_id
      type(basket_paths_t) :: res
      type(rng_t), allocatable :: rngs(:)
      real(dp), allocatable :: base(:), times(:), log_fwd(:, :), x(:, :), vols(:, :), variance(:, :), quanto(:)
      real(dp), allocatable :: shocks(:, :, :), children(:, :, :), split(:, :), seg(:)
      real(dp) :: dt
      integer :: refine, first, pieces, n, nt, lvl, i, j, k, c, nshock, g, group_size
      refine = 0
      if (present(refinement)) refine = refinement
      first = 0
      if (present(first_group_id)) first = first_group_id
      nt = size(observation_times)
      if (nt < 2 .or. observation_times(1) /= 0.0_dp) error stop 'observation grid must increase from zero'
      if (any(observation_times(2:) - observation_times(:nt - 1) <= 0.0_dp)) error stop 'observation grid must increase from zero'
      if (.not. all(is_finite(observation_times))) error stop 'observation times must be finite'
      base = monitoring_grid(model, observation_times)
      if (refine < 0 .or. refine > 8) error stop 'refinement must be an integer from 0 to 8'
      if (size_ < 1 .or. (config%antithetic .and. mod(size_, 2) /= 0)) &
         error stop 'path block must contain complete independent groups'
      pieces = 2**refine
      allocate (times(0))
      do i = 1, size(base) - 1
         seg = linspace(base(i), base(i + 1), pieces + 1)
         times = [times, seg(1:pieces)]
      end do
      times = [times, base(size(base))]
      log_fwd = model%log_forwards(times)
      n = model%n_assets()
      allocate (rngs(0:refine))
      do lvl = 0, refine
         call rngs(lvl)%seed(stream_seed(config%seed, block_id, lvl))
      end do
      allocate (x(size_, n), vols(size_, n), variance(size_, n), split(size_, n))
      x = 0.0_dp
      allocate (res%assets(size_, size(times), n), res%quadratic_variance(size_, size(times), n))
      res%quadratic_variance = 0.0_dp
      do k = 1, n
         res%assets(:, 1, k) = model%forward_levels(1, k)
      end do
      quanto = model%fx_vols*model%equity_fx_correlations
      k = 1
      do i = 1, size(base) - 1
         allocate (shocks(size_, n, 1))
         call draws(rngs(0), size_, n, config%antithetic, shocks(:, :, 1))
         do lvl = 1, refine
            nshock = size(shocks, 3)
            allocate (children(size_, n, 2*nshock))
            do c = 1, nshock
               call draws(rngs(lvl), size_, n, config%antithetic, split)
               children(:, :, 2*c - 1) = (shocks(:, :, c) + split)/sqrt(2.0_dp)
               children(:, :, 2*c) = (shocks(:, :, c) - split)/sqrt(2.0_dp)
            end do
            call move_alloc(children, shocks)
         end do
         do c = 1, size(shocks, 3)
            dt = times(k + 1) - times(k)
            do j = 1, n
               vols(:, j) = model%surfaces(j)%evaluate(times(k) + 0.5_dp*dt, x(:, j))
            end do
            variance = vols**2*dt
            x = x + matmul(shocks(:, :, c), transpose(model%root))*vols*sqrt(dt) - 0.5_dp*variance - &
                vols*spread(quanto, 1, size_)*dt
            res%quadratic_variance(:, k + 1, :) = res%quadratic_variance(:, k, :) + variance
            do j = 1, n
               res%assets(:, k + 1, j) = exp(log_fwd(k + 1, j) + x(:, j))
            end do
            k = k + 1
         end do
         deallocate (shocks)
      end do
      if (.not. all(is_finite(res%assets)) .or. any(res%assets <= 0.0_dp) .or. .not. all(is_finite(res%quadratic_variance))) &
         error stop 'nonfinite basket path or integrated variance'
      group_size = merge(2, 1, config%antithetic)
      allocate (res%independent_group_ids(size_))
      do g = 1, size_
         res%independent_group_ids(g) = first + mod(g - 1, size_/group_size)
      end do
      res%observation_times = times
      res%block_id = block_id
      res%refinement = refine
   end function basket_simulate_block

   !> reproducible stream seed for one (seed, block, level)
   pure integer function stream_seed(seed, block_id, level) result(s)
      integer, intent(in) :: seed, block_id, level
      integer(kind=8) :: h
      h = int(seed, 8)*1000003_8 + int(block_id, 8)*7919_8 + int(level, 8)*104729_8 + 12345_8
      s = int(modulo(h, 2147483647_8))
   end function stream_seed

   !> all paths in one block (CorrelatedLocalVolModel.simulate_paths)
   function basket_simulate_paths(model, observation_times, config, refinement) result(res)
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: observation_times(:)
      type(lsv_mc_config_t), intent(in) :: config
      integer, intent(in), optional :: refinement
      type(basket_paths_t) :: res
      res = basket_simulate_block(model, observation_times, config, 0, config%paths, refinement)
   end function basket_simulate_paths

   !> number of blocks of groups_per_block independent groups (iter_path_blocks)
   integer function basket_n_path_blocks(config, groups_per_block) result(nb)
      type(lsv_mc_config_t), intent(in) :: config
      integer, intent(in) :: groups_per_block
      integer :: group_size
      if (groups_per_block < 1) error stop 'groups_per_block must be a positive integer'
      group_size = merge(2, 1, config%antithetic)
      if (mod(config%paths, group_size) /= 0) error stop 'path count must contain complete independent groups'
      nb = (config%paths/group_size + groups_per_block - 1)/groups_per_block
   end function basket_n_path_blocks

   !> block number block (0-based) of the iteration; the last block may be smaller
   function basket_path_block(model, observation_times, config, groups_per_block, block, refinement) result(res)
      type(correlated_local_vol_model_t), intent(in) :: model
      real(dp), intent(in) :: observation_times(:)
      type(lsv_mc_config_t), intent(in) :: config
      integer, intent(in) :: groups_per_block, block
      integer, intent(in), optional :: refinement
      type(basket_paths_t) :: res
      integer :: group_size, groups, first, size_
      group_size = merge(2, 1, config%antithetic)
      groups = config%paths/group_size
      first = block*groups_per_block
      if (block < 0 .or. first >= groups) error stop 'block index out of range'
      size_ = group_size*min(groups_per_block, groups - first)
      res = basket_simulate_block(model, observation_times, config, block, size_, refinement, first)
   end function basket_path_block

end module svm_basket
