# fstochvolmodels

[![CI](https://github.com/Beliavsky/fstochvolmodels/actions/workflows/ci.yml/badge.svg)](https://github.com/Beliavsky/fstochvolmodels/actions/workflows/ci.yml)

A Fortran translation of the core of [StochVolModels](https://github.com/ArturSepp/StochVolModels)
by Artur Sepp (MIT License). It covers pricing, simulation and calibration for the
Karasinski–Sepp log-normal stochastic volatility model with quadratic drift (LogSV), with the
Heston model as a benchmark, and the generic finite-difference PDE solvers with the LogSV and
local-volatility PDE pricers, including local-stochastic volatility (LSV). The package builds with the [Fortran Package Manager](https://fpm.fortran-lang.org).

Reference: A. Sepp and P. Rakhmonov (2024), *Log-normal stochastic volatility model with quadratic
drift*, International Journal of Theoretical and Applied Finance 26(8), 2450003. Equation numbers in
the source comments refer to that article.

## Build and run

```
fpm build --profile release
fpm test  --profile release
fpm run quickstart --profile release
fpm run calibrate_btc_logsv --profile release --flag "-fopenmp"           # README fit, fourier={}
fpm run calibrate_btc_logsv --profile release --flag "-fopenmp" -- legacy # uniform-grid objective
fpm run logsv_vs_heston_btc --profile release --flag "-fopenmp"
fpm run logsv_densities --profile release --flag "-fopenmp"
fpm run prepared_grid --profile release --flag "-fopenmp"           # scenarios and greeks
fpm run pde_examples --profile release                               # PDE solvers and pricers
```

`-fopenmp` is optional. It parallelises the affine-expansion ODEs and the calibration Jacobian over
the Fourier nodes. On 4 cores the README Bitcoin fit takes 12 s with controlled quadrature and
analytic gradients, and 7 s with the legacy grid.

```fortran
use stochvolmodels
type(logsv_params_t) :: params
type(option_chain_t) :: chain
type(fourier_settings_t) :: fourier          ! defaults: price_atol = 1e-6, as Python fourier={}
type(vec_t), allocatable :: prices(:), ivols(:)
params = logsv_params(sigma0=1.0_dp, theta=1.0_dp, kappa1=5.0_dp, kappa2=5.0_dp, beta=0.2_dp, volvol=2.0_dp)
chain  = get_uniform_chain([0.25_dp, 0.5_dp], [1.0_dp], [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp])
prices = logsv_price_chain(chain, params)                   ! legacy uniform grid (Python default)
prices = logsv_chain_pricer(params, chain, fourier=fourier) ! controlled quadrature
ivols  = chain%compute_model_ivols_from_chain_data(prices)
```

A prepared grid keeps the transform coefficients of an accepted controlled grid. It reprices new
quotes at the prepared maturities, initial-state scenarios, the state sensitivity and forward
delta and gamma with no further transform evaluations. Every query is checked on the stored grid.
A failed check returns `ok = .false.`; `refined_for` then evaluates only the new frequencies:

```fortran
type(prepared_fourier_grid_t) :: grid, risk
type(vec_t), allocatable :: deltas(:), gammas(:), vegas(:)
logical :: ok
character(len=:), allocatable :: msg
call logsv_prepare_fourier(chain, params, grid, ok, msg)        ! LogSVPricer.prepare_fourier
call grid%price_chain(chain, prices, ok, msg, state=1.1_dp)     ! sigma0 scenario
call grid%refined_for(chain, risk, ok, msg, sensitivity_atol=1e-7_dp, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
call risk%state_sensitivity(chain, vegas, ok, msg, atol=1e-7_dp) ! d premium / d sigma0
call risk%forward_greeks(chain, deltas, gammas, ok, msg, delta_atol=1e-7_dp, gamma_atol=1e-7_dp)
```

`heston_prepare_fourier` is the Heston counterpart, with the state `v0`. Query tolerances are set
with a `fourier_overrides_t`; only its allocated components (`price_atol`, `price_rtol`,
`price_atol_quotes`, `time_values`) replace the preparation defaults, as Python merges the keys
of its `fourier` dict.

The PDE solvers propagate a density forward or a value backward on nonuniform grids. A LogSV
chain priced by one forward ADI solve of the joint law of (log(S/F), sigma):

```fortran
type(logsv_pde_pricer_t) :: pde
type(logsv_pde_result_t) :: res
pde%steps_per_interval = [128]                   ! default grid; set pde%grid and pde%has_grid to override
res = pde%price_chain_detailed(chain, params)    ! res%prices, res%implied_vols, res%expiries, res%steps
```

The same pricer takes an LSV model: LogSV with a leverage surface L(t, x), the parameters' vol
backbone and an optional fixed log-forward jump. `lsv_mc_price_chain` prices it by Monte Carlo:

```fortran
type(lsv_model_t) :: lsv
lsv = new_lsv_model(params, new_leverage_surface(times, grid1d_uniform(-1.5_dp, 1.5_dp, 7), values), &
                    fixed_log_forward_jump_t(intensity=0.5_dp, jump_size=-0.1_dp))
res = pde%price_chain_detailed(chain, lsv)
mc = lsv_mc_price_chain(chain, lsv, lsv_mc_config_t(paths=50000, steps_per_year=180))
```

Per-maturity arrays (numba `List[np.ndarray]` in Python) are `type(vec_t)` arrays with an
allocatable component `v(:)`. Option types are the character codes `'C'`, `'P'`, `'IC'` and `'IP'`.

## Module map

| Fortran module | Python source |
|---|---|
| `svm_kinds`, `svm_utils` | `utils/funcs.py`, `utils/config.py` |
| `svm_random` | `numpy.random.RandomState` (MT19937 and the legacy polar Gaussian), bit-identical |
| `svm_bsm` | the `vanilla-option-pricers` dependency: Black and Bachelier prices, Greeks, implied vols |
| `svm_option_chain`, `svm_sample_chains` | `data/option_chain.py` (`OptionChain`), `utils/var_swap_pricer.py`, `data/sample_option_chains.py` (BTC chain) |
| `svm_mgf_pricer` | `utils/mgf_pricer.py` |
| `svm_fourier_quadrature` | `utils/_fourier_quadrature.py`: controlled Gauss–Kronrod quadrature (`fourier={}`) |
| `svm_prepared_fourier` | `pricers/_prepared_fourier.py`, `pricers/_prepared_logsv.py`, `PreparedHestonGrid` |
| `svm_fourier_calibration` | `pricers/_fourier_calibration.py`: stress preflight, fixed-grid fit, validation and restart |
| `svm_ode` | `scipy.integrate.solve_ivp(method='RK45')`, including scipy's step control and default tolerances |
| `svm_logsv_params` | `models/logsv/params.py` (classical model, with the optional vol backbone) |
| `svm_logsv_affine` | `models/logsv/affine_expansion.py` |
| `svm_logsv_sensitivities` | `models/logsv/_calibration_sensitivities.py`: analytic calibration gradients |
| `svm_logsv_moments` | `models/logsv/moments.py`, `fitters/logsv_backbone.py` |
| `svm_logsv_simulation` | `models/logsv/simulation.py`, `LogSvModel.simulate_paths`, `simulate_vol_paths` |
| `svm_logsv_pricer` | `pricers/logsv_pricer.py` (`LogSVPricer`) |
| `svm_heston` | `models/heston/*.py` (including the robust `log_mgf_grid`), `pricers/heston_pricer.py` (Euler and QE-M Monte Carlo) |
| `svm_gmm` | the vanilla pricers of `pricers/gmm_pricer.py` |
| `svm_mc_payoffs` | `utils/mc_payoffs.py` |
| `svm_pde_grids`, `svm_pde_tridiagonal` | `pde_solvers/grids.py`, `pde_solvers/tridiagonal.py` |
| `svm_pde_1d` | `pde_solvers/{coefficients,boundaries,operators_1d,diagnostics,solver_1d,_prepared_forward}.py`: theta scheme with weighted-adjoint forward densities |
| `svm_pde_2d` | `pde_solvers/{operators_2d,adi,solver_2d}.py`: Douglas, Craig–Sneyd and Hundsdorfer–Verwer ADI |
| `svm_pde_jumps` | `pde_solvers/{jumps,exponential_jumps,compound_poisson,poisson}.py`: translations, exponential marks, Poisson splitting |
| `svm_tdist` | `models/tdist/*.py`, `pricers/tdist/analytics.py`, `pricers/tdist_pricer.py`: floored Student-t law, martingale drift, prices, t-vols, per-slice calibration |
| `svm_inverse_gamma` | `models/inverse_gamma/terminal.py`, `pricers/inverse_gamma_pricer.py`: inverse-gamma/normal mixture on a generalized Gauss-Laguerre rule |
| `svm_hawkes_jd` | `models/hawkes_jd/*.py`, `pricers/hawkes_jd_pricer.py`: Riccati transform, Fourier prices with and without the risk kernel, calibrations, Monte Carlo |
| `svm_regime_logsv` | `models/regime_logsv/*.py`, `pricers/regime_switch_logsv_pricer.py`: CRRA equilibrium, induced risk-neutral state, state-conditional transforms and prices, Monte Carlo |
| `svm_tgarch` | `models/tgarch/*.py`: discrete threshold-volatility recursion under P, exact Q and limit Q, likelihood-ratio weights |
| `svm_basket` | `models/basket/*.py`: correlated local-vol equity basket with quanto drift, monitoring grids, dyadically refined path blocks |
| `svm_products` | `products/{payoffs,accumulator,barrier_reverse_convertible}.py`, `pricers/_barrier_monitoring.py`: payoffs, accumulator terms and state, BRC terms, Brownian-bridge barrier weights |
| `svm_product_pricers` | `pricers/accumulator.py` (forward-density quotes and marks with mesh certification), `pricers/barrier_reverse_convertible.py` (Monte Carlo marks and par coupons with Frechet knock-in bounds) |
| `svm_least_squares` | bounded nonlinear least squares in place of `scipy.optimize.least_squares` (projected Levenberg-Marquardt) |
| `svm_dupire` | `fitters/dupire.py`, `fitters/sparse_local_vol.py`, `check_call_slice` of `fitters/surface_checks.py`: Dupire recovery, variance buckets, sparse smile fit |
| `svm_lsv_fitters` | `fitters/lsv_{projection,fixed_point,parametric,market,market_pipeline}.py`: leverage projection, fixed-point and parametric calibration, market adapter and pipeline |
| `svm_rough_kernel` | `models/rough_logsv/{rough_kernel,kernel_fit}.py`: L2 kernel errors and optimal weights, European quadrature rules, moment-matched and positive kernel fits |
| `svm_split_simulation` | `models/rough_logsv/split_simulation.py` and the rough chain pricers of `pricers/logsv_pricer.py`: drift ODE and diffusion splitting of the lifted rough LogSV |
| `svm_rough_logsv` | `models/rough_logsv/{params,_classical_pde,history,multilevel}.py`, `pricers/rough_logsv_pricer.py`: H = 1/2 PDE, history solver, multilevel estimator and pricer |
| `svm_rate_core` | `utils/rate_core.py`, `pricers/factor_hjm/{rate_evaluate,rate_logsv_ivols,double_exp_pricer}.py` and the normal implied vol of `vanilla_option_pricers`: curves, Hull-White helpers, normal and SABR-type vols, the double-exponential pricer |
| `svm_factor_hjm` | `pricers/factor_hjm/{rate_factor_basis,rate_logsv_params}.py`: Cheyette, Nelson-Siegel and piecewise-exponential bases, single- and multi-factor parameters, annuity and T-forward measure transforms |
| `svm_rate_logsv` | `pricers/factor_hjm/{rate_affine_expansion,rate_logsv_pricer,factor_hjm_pricer}.py`: MGF affine expansion, futures convexity, swaption and futures-option pricers, Monte Carlo |
| `svm_rate_chains` | `SwOptionChain` and `FutOptionChain` of `data/option_chain.py`, `RateLogSVPricer` and `RateFutLogSVPricer`, and the remaining Monte Carlo helpers of `rate_logsv_pricer.py` |
| `svm_vol_estimation` | `estimation/{ohlc,realized_volatility}.py`, `estimation/forecasting/*.py`: OHLC variance estimators, forward realized targets, volatility features, five forecast models (expanding mean, persistence, EWMA, HAR, pooled OHLC NNLS), walk-forward forecasts and losses |
| `svm_lsv` | `models/lsv/{model,propagation,simulation}.py`, `pricers/lsv_mc_pricer.py`: leverage surfaces, backbone, fixed log-forward jumps, PDE propagation and Monte Carlo |
| `svm_pde_pricers` | `pricers/logsv_pde_pricer.py`, `pricers/local_vol_pde_pricer.py`, `models/logsv/coefficients.py`, `models/lsv/local_vol.py` (surfaces, parametric formulas and coefficients) |
| `svm_optimize` | `scipy.optimize.minimize(method='SLSQP')`, using Jacob Williams' SLSQP |
| `stochvolmodels` | umbrella module |

LogSV calibration supports `LOGSV_PARAMS4`, `LOGSV_PARAMS5`, `LOGSV_PARAMS_WITH_VARSWAP_FIT` and, as
an extension, `LOGSV_PARAMS6`. It covers all five `ConstraintsType` variants and both the analytic
and the fixed-random Monte Carlo engines. Passing `fourier=` selects the controlled calibration,
which uses analytic gradients for PARAMS4 and PARAMS5 as Python does. Heston is calibrated under
the Feller constraint, on either grid.

## Validation

`fpm test` runs two programs.

**`test_python_reference`** rebuilds the cases in `test/reference/python_*.txt`. Those files are
written by the Python package itself through `tools/gen_reference.py` and compared case by case:

* **Legacy Fourier:** LogSV prices and IVs for four parameter sets, both measures and both
  expansion orders, on a synthetic and the BTC chain. These match to about 1e-11 in premium, because
  the RK45 replica reproduces scipy's step sequence. The same agreement holds for options on
  quadratic variance, the three densities, vol-backbone pricing and Heston prices.
* **Controlled Fourier:** the adaptive grids are identical to Python's (same panel edges,
  evaluation and refinement counts), prices agree to about 1e-10, and the calibration Jacobians to
  about 1e-14.
* **Prepared grids:** for LogSV (both measures) and Heston, the prepared and refined grids are
  identical to Python's, and every query passes or fails its grid check as in Python. Scenario
  prices, state sensitivities and forward greeks agree to about 1e-13.
* **PDE solvers:** 1-D theta and 2-D ADI solutions (all three schemes, forward and backward,
  natural, Dirichlet and linear-extrapolation boundaries, time-dependent coefficients) agree with
  Python bit for bit in most cases and otherwise to about 1e-14. So do the jump operators and the
  solvers with exponential or fixed-size jumps, the LogSV PDE prices and default grid, and the
  local-volatility prices.
* **LSV:** leverage surfaces, model queries and coefficients match Python exactly. LSV PDE prices
  with a leverage surface, a backbone or a fixed jump, and their default grids, agree to about
  1e-15, as do the parametric local-volatility formulas and prices. The Monte Carlo engine uses
  this package's generator rather than numpy's PCG64, so it is checked statistically against the
  PDE.
* **Terminal laws:** Student-t densities, drifts, prices and t-vols agree with Python to about
  1e-14 and its per-slice calibrations to 6e-6; inverse-gamma/normal quadrature rules, martingale
  shifts and prices to about 1e-11.
* **Hawkes jump-diffusion:** Fourier prices, implied vols and risk-kernel forwards agree with
  Python to about 1e-14, and seeded Monte Carlo paths match it exactly.
* **Regime-switching LogSV:** equilibrium coefficients and induced states agree with Python to
  about 1e-12, state-conditional log MGFs to 1e-10 and chain prices to 1e-12. Python integrates
  with DOP853 and this port with tighter RK45 tolerances, so agreement is limited by Python's
  integration tolerances. Its Monte Carlo is checked statistically against the Fourier prices.
* **TGARCH and basket:** limit parameters, step grids, exact-Q laws, monitoring grids, forward
  interpolation and quanto coefficients match Python exactly. Their simulations use numpy's
  PCG64 in Python and this package's generator here, so terminal moments are compared within
  Monte Carlo error.
* **Products:** accumulator states, PDE par strikes, marks and survival probabilities agree with
  Python to about 1e-10; Brownian-bridge barrier weights and resolved BRC marks match exactly;
  BRC Monte Carlo marks agree within sampling error.
* **Affine-expansion solvers:** the stiff BDF option (a port of scipy's BDF with the analytic
  Jacobian) agrees with Python to about 1e-14 and the semi-analytic fixed-point option to 1e-12.
* **LSV and Dupire fitters:** conditional moments, leverage projection and the fixed-point
  calibration agree with Python to about 1e-15; Dupire local variance, masks and variance buckets
  to 1e-13. The parametric, pipeline and sparse local-vol fits use a different least-squares
  method from scipy and agree at the optimum to between 1e-8 and 2e-4.
* **Rough LogSV:** the H = 1/2 PDE transforms and prices, the history solver, conditional
  payoffs, exact discrete moments, the Brownian bridge, kernel errors and moment targets, and the
  split-step simulations and chain pricers agree with Python to between 1e-16 and 1e-11. The
  multilevel estimator draws its normals from Mersenne Twister streams instead of scrambled Sobol
  nets and PCG64, so its prices agree with Python within their confidence intervals. Kernel
  nodes are optimized by projected BFGS instead of L-BFGS-B; the H = 0.3 three-node European
  rule reaches an L2 error within 15% of Python's.
* **Factor HJM rates:** curves, bases, measure transforms (with scipy's RK45 dense output
  reproduced for `t_eval`), the affine-expansion MGF by RK45 and BDF, the convexity adjustment,
  the swaption and futures-option smiles and the seeded Monte Carlo simulations agree with
  Python to between 1e-16 and 1e-12. The not-a-knot spline stands in for `splrep`/`splev`; the
  SABR-type fit uses projected Levenberg-Marquardt instead of `curve_fit` and agrees to 6e-6.
  The swaption-cube and futures-option chains and their chain pricers agree to 2e-13. Four
  Python helpers raise as written and are translated with the evident fix, each documented at
  the routine: `simulate_logsv_swap_approx_terminal` (missing swap tenor), `compute_mc_vars_payoff`
  and `calculate_swap_rate_terminal` (missing schedule), `logsv_mc_chain_pricer` (stale simulation
  call; `rate_logsv_mc_chain_pricer` here) and `simulate_logsv_futures_MF2` (misordered arguments).
  Their references come from the Python code with the same fixes patched in memory, and agree to
  1e-14.
* **Estimation and forecasting:** the OHLC estimators, per-date aggregation of intraday bars,
  forward targets, features, model fits and predictions, purged walk-forward forecasts (expanding
  and rolling) and their losses and comparisons agree with Python to 1e-13 or better, on synthetic
  bars with missing values. pandas objects become arrays with NaN for missing values and 1-based
  row positions instead of timestamps. Intraday bars are aggregated by calendar date (YYYYMMDD
  integers), which matches `resample("B")` for weekday bars, and the annualisation factor is
  explicit (`ohlc_annualization_factor` translates a pandas frequency string).
* **Monte Carlo:** fixed-random LogSV prices and seeded Heston Euler and QE-M paths agree to
  machine precision.
* **Calibration:** the README Bitcoin LogSV fit with `fourier={}` reproduces Python's parameters
  to 3e-14, and the legacy LogSV fit to 2e-6. The Heston fits agree to 5e-4 relative. Their optimum
  lies on the Feller boundary in a valley that is flat in kappa, where both fits have the same
  objective value to 1e-11.

**`test_stochvolmodels`** holds 45 self-contained checks: the quickstart values, the Heston benchmark
on the legacy grid and with controlled quadrature, a bit-level match with the Python simulation
kernel, Fourier against Monte Carlo, put–call parity, measures, densities, the backbone and the
calibration modes, LSV Monte Carlo against the LSV PDE, a Hawkes calibration, regime-switching Monte Carlo against Fourier, and the documented factor HJM
swaption smiles and annuity-measure bound.

To regenerate the references, run `python tools/gen_reference.py {core|controlled|calib|prepared|pde|jumps|lsv|terminal|hawkes|regime|discrete|products|solvers|fitters|rough|rates|rate_chains|estimation} OUTPUT`
with the StochVolModels source on `PYTHONPATH`. The `calib` section takes tens of minutes in
Python.

## Not translated

* Plotting, data fetching and the paper replication scripts.
