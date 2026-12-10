"""Generate reference values from the Python StochVolModels package for the Fortran tests.

Usage (package source on PYTHONPATH):
    python tools/gen_reference.py SECTION OUTPUT

SECTION is one of
    core        legacy Fourier prices, IVs, densities, backbone, Heston, fixed-random MC (fast)
    controlled  controlled Fourier quadrature prices, plans and calibration Jacobians
    calib       legacy and controlled calibrations (slow: scipy solve_ivp per node)
    prepared    prepared Fourier grids: scenario prices, state sensitivities, forward greeks, refinement
    pde         finite-difference solvers (1-D theta, 2-D ADI) and the LogSV and local-vol PDE pricers
    jumps       PDE jump operators: translations, exponential marks, Poisson processes in the solvers
    lsv         LSV model: leverage surfaces, backbones and fixed log-forward jumps in LogSvPdePricer;
                parametric local-volatility formulas
    terminal    one-maturity terminal laws: Student-t (prices, drift, calibration) and inverse-gamma/normal
    hawkes      Hawkes jump-diffusion: Fourier prices with and without the risk kernel, seeded Monte Carlo
    regime      regime-switching LogSV: equilibrium, risk-neutral state, transforms, chain prices
    discrete    TGARCH recursion and correlated local-vol basket: exact parts and Monte Carlo moments
    products    payoffs, accumulator state and PDE quotes, barrier monitoring, BRC marks
    solvers     LogSV affine expansion with the stiff BDF solver and the semi-analytic fixed point
    fitters     LSV projection, fixed point and parametric calibration, Dupire, market pipeline, sparse local vol
    rough       rough LogSV: classical PDE, history solver, multilevel, kernels, split-step simulation
    rates       factor HJM rates: curves, bases, measure transforms, affine expansion, DE pricers, Monte Carlo
    rate_chains swaption and futures-option chains, chain pricers, fixed Monte Carlo helpers
    estimation  OHLC variance estimators, forward targets, features, forecast models, walk-forward

Each output line is ``key n v1 ... vn``. The Fortran test test/test_python_reference.f90
rebuilds each case and compares.
"""
import sys
import numpy as np
import pandas as pd

from stochvolmodels.pricers.logsv_pricer import (
    LogSVPricer, LogsvModelCalibrationType, ConstraintsType,
    logsv_mc_chain_pricer_fixed_randoms, LOGSV_BTC_PARAMS, _chain_transforms,
)
from stochvolmodels.pricers.heston_pricer import HestonPricer, HestonParams
from stochvolmodels.models.logsv.params import LogSvParams
from stochvolmodels.models.logsv.affine_expansion import ExpansionOrder
from stochvolmodels.models.logsv.simulation import get_randoms_for_chain_valuation
from stochvolmodels.models.logsv._calibration_sensitivities import calibration_transform_jacobian
from stochvolmodels.models.heston import HestonModel
from stochvolmodels.data.option_chain import OptionChain
from stochvolmodels.data.sample_option_chains import get_btc_test_chain_data
from stochvolmodels.utils.config import VariableType
from stochvolmodels.utils import _fourier_quadrature as fq

OUT = None


def put(key, values):
    values = np.atleast_1d(np.asarray(values, dtype=float)).ravel()
    OUT.write(f"{key} {values.size} " + " ".join(repr(float(v)) for v in values) + "\n")
    OUT.flush()


def flat(xs):
    return np.concatenate([np.asarray(x, dtype=float) for x in xs])


LOGSV_SETS = {
    "qs": LogSvParams(sigma0=1.0, theta=1.0, kappa1=5.0, kappa2=5.0, beta=0.2, volvol=2.0),
    "base": LogSvParams(sigma0=0.40, theta=0.34, kappa1=2.0, kappa2=3.0, beta=-0.40, volvol=0.65),
    "alt": LogSvParams(sigma0=0.28, theta=0.40, kappa1=2.0, kappa2=3.0, beta=-0.65, volvol=0.85),
    "btc": LogSvParams(sigma0=0.8376, theta=1.0413, kappa1=3.1844, kappa2=3.058, beta=0.1514, volvol=1.8458),
}
HESTON_SETS = {
    "h1": HestonParams(v0=0.04, theta=0.04, kappa=2.0, rho=-0.7, volvol=0.3),
    "h2": HestonParams(v0=0.04, theta=0.04, kappa=0.5, rho=-0.9, volvol=1.0),
    "hbtc": HestonParams(v0=0.8, theta=1.0, kappa=2.0, rho=0.0, volvol=2.0),
}


def uniform_chain():
    return OptionChain.get_uniform_chain(
        ttms=np.array([1.0 / 52.0, 0.25, 1.0, 2.0]), ids=np.array(["1w", "3m", "1y", "2y"]),
        forwards=np.array([1.0]), strikes=np.array([0.6, 0.8, 0.9, 1.0, 1.1, 1.25, 1.6]))


def qvar_chain():
    return OptionChain(ttms=np.array([0.25, 1.0]), forwards=np.array([1.0, 1.0]),
                       strikes_ttms=(np.array([0.08, 0.12, 0.16, 0.25]), np.array([0.08, 0.12, 0.16, 0.25])),
                       optiontypes_ttms=(np.array(["C"] * 4), np.array(["C"] * 4)), ids=np.array(["3m", "1y"]))


def backbone_params():
    pb = LogSvParams(sigma0=0.40, theta=0.34, kappa1=2.0, kappa2=3.0, beta=-0.40, volvol=0.65)
    pb.set_vol_backbone(pd.Series([1.1, 0.9, 1.0], index=[0.1, 0.5, 2.0]))
    return pb


def section_core():
    pricer = LogSVPricer()
    btc = get_btc_test_chain_data()
    uni = uniform_chain()
    for name, params in LOGSV_SETS.items():
        for cname, chain in (("uni", uni), ("btc", btc)):
            for spot in (True, False):
                for order in (ExpansionOrder.SECOND, ExpansionOrder.FIRST):
                    if order == ExpansionOrder.FIRST and (cname == "btc" or not spot):
                        continue
                    prices = pricer.price_chain(chain, params, is_spot_measure=spot, expansion_order=order)
                    put(f"logsv_price_{name}_{cname}_{'spot' if spot else 'inv'}_{order.name.lower()}", flat(prices))
        put(f"logsv_ivol_{name}_btc", flat(pricer.compute_model_ivols_for_chain(btc, params)))
    for name in ("base", "alt"):
        put(f"logsv_qvar_{name}", flat(pricer.price_chain(qvar_chain(), LOGSV_SETS[name],
                                                          variable_type=VariableType.Q_VAR)))
    p = LOGSV_SETS["base"]
    put("pdf_x_base", pricer.logsv_pdfs(p, ttm=1.0, space_grid=np.linspace(-1.5, 1.0, 26)))
    put("pdf_sigma_base", pricer.logsv_pdfs(p, ttm=1.0, space_grid=np.linspace(0.05, 1.0, 20),
                                            variable_type=VariableType.SIGMA))
    put("pdf_qvar_base", pricer.logsv_pdfs(p, ttm=1.0, space_grid=np.linspace(0.02, 0.4, 20),
                                           variable_type=VariableType.Q_VAR))
    pb = backbone_params()
    put("logsv_price_backbone_uni", flat(pricer.price_chain(uni, pb)))
    put("logsv_price_backbone_hist_uni", flat(pricer.price_chain(uni, pb, historical_backbone_order=True)))
    hp = HestonPricer()
    for name, params in HESTON_SETS.items():
        put(f"heston_price_{name}_uni", flat(hp.price_chain(uni, params)))
        put(f"heston_price_{name}_btc", flat(hp.price_chain(btc, params)))
    put("heston_qvar_h1", flat(hp.price_chain(qvar_chain(), HESTON_SETS["h1"], variable_type=VariableType.Q_VAR)))
    W0s, W1s, dts = get_randoms_for_chain_valuation(ttms=btc.ttms, nb_path=2000, nb_steps_per_year=360, seed=10)
    for name in ("btc", "base"):
        params = LOGSV_SETS[name]
        prices, stds = logsv_mc_chain_pricer_fixed_randoms(
            ttms=btc.ttms, forwards=btc.forwards, discfactors=btc.discfactors, strikes_ttms=btc.strikes_ttms,
            optiontypes_ttms=btc.optiontypes_ttms, W0s=W0s, W1s=W1s, dts=dts, v0=params.sigma0,
            theta=params.theta, kappa1=params.kappa1, kappa2=params.kappa2, beta=params.beta,
            volvol=params.volvol, vol_backbone_etas=np.ones(4))
        put(f"logsv_mcfixed_{name}_btc", flat(prices))
        put(f"logsv_mcfixed_std_{name}_btc", flat(stds))
    for scheme in ("euler", "qe_m"):
        paths = HestonModel(HESTON_SETS["h1"]).simulate_paths(
            measure="Q_MMA", observation_times=np.array([0.0, 0.25, 1.0]), spot0=1.0, n_paths=1000,
            steps_per_year=52, seed=5, mc_scheme=scheme)
        put(f"heston_paths_{scheme}", np.r_[paths.states["log_zero_drift_return"][:5, -1],
                                            paths.states["variance"][:5, -1],
                                            paths.states["quadratic_variance"][:5, -1],
                                            paths.states["log_zero_drift_return"][:, -1].mean()])


def section_controlled():
    pricer = LogSVPricer()
    btc = get_btc_test_chain_data()
    uni = uniform_chain()
    for name, params in LOGSV_SETS.items():
        for cname, chain in (("uni", uni), ("btc", btc)):
            put(f"cf_logsv_price_{name}_{cname}", flat(pricer.price_chain(chain, params, fourier={})))
            # the accepted plan of the chain integration
            ttms = np.asarray(chain.ttms, dtype=float)
            settings = fq.vanilla_settings_by_expiry({}, chain.strikes_ttms)
            plan, _, diag = fq.integrate_vanilla_chain(
                lambda phi: _chain_transforms(params, ttms, phi, np.zeros_like(phi), np.zeros_like(phi)),
                ttms=ttms, forwards=chain.forwards, discfactors=chain.discfactors,
                strikes_ttms=chain.strikes_ttms, optiontypes_ttms=chain.optiontypes_ttms,
                is_spot_measure=True, settings=settings)
            put(f"cf_logsv_edges_{name}_{cname}", plan.edges)
            put(f"cf_logsv_evals_{name}_{cname}", [diag.evaluations, diag.refinements])
        put(f"cf_logsv_price_{name}_uni_inv", flat(pricer.price_chain(uni, params, fourier={},
                                                                      is_spot_measure=False)))
        put(f"cf_logsv_price_{name}_uni_tight", flat(pricer.price_chain(uni, params, fourier={"price_atol": 1e-9})))
    put("cf_logsv_price_backbone_uni", flat(pricer.price_chain(uni, backbone_params(), fourier={})))
    hp = HestonPricer()
    for name, params in HESTON_SETS.items():
        put(f"cf_heston_price_{name}_uni", flat(hp.price_chain(uni, params, fourier={})))
        put(f"cf_heston_price_{name}_btc", flat(hp.price_chain(btc, params, fourier={})))
    # analytic transform Jacobians on a few nodes
    phi = -0.5 + 1j * np.array([0.0, 0.7, 3.0, 11.0])
    for fit_kappa1 in (False, True):
        values = list(calibration_transform_jacobian(LOGSV_SETS["btc"], btc.ttms, phi, fit_kappa1=fit_kappa1))
        logs = np.array([v[0] for v in values])
        ders = np.array([v[1] for v in values])
        tag = "p5" if fit_kappa1 else "p4"
        put(f"cf_jac_logs_{tag}", np.r_[logs.real.ravel(), logs.imag.ravel()])
        put(f"cf_jac_ders_{tag}", np.r_[ders.real.ravel(), ders.imag.ravel()])


def section_calib():
    pricer = LogSVPricer()
    btc = get_btc_test_chain_data()
    hp = HestonPricer()
    start = LogSvParams(sigma0=1.2, theta=0.6, kappa1=2.21, kappa2=2.18, beta=-0.5, volvol=1.0)

    def logsv_vec(fit):
        return [fit.sigma0, fit.theta, fit.kappa1, fit.kappa2, fit.beta, fit.volvol]

    fit = pricer.calibrate_model_params_to_chain(
        option_chain=btc, params0=start, fourier={}, model_calibration_type=LogsvModelCalibrationType.PARAMS4,
        constraints_type=ConstraintsType.MMA_MARTINGALE)
    put("calib_cf_logsv_params4_mma", logsv_vec(fit))
    hfit = hp.calibrate_model_params_to_chain(btc, HESTON_SETS["hbtc"], fourier={})
    put("calib_cf_heston_btc", [hfit.v0, hfit.theta, hfit.kappa, hfit.rho, hfit.volvol])
    fit = pricer.calibrate_model_params_to_chain(
        option_chain=btc, params0=start, model_calibration_type=LogsvModelCalibrationType.PARAMS4,
        constraints_type=ConstraintsType.MMA_MARTINGALE)
    put("calib_logsv_params4_mma", logsv_vec(fit))
    hfit = hp.calibrate_model_params_to_chain(btc, HESTON_SETS["hbtc"])
    put("calib_heston_btc", [hfit.v0, hfit.theta, hfit.kappa, hfit.rho, hfit.volvol])


def prepared_chains(scale):
    """Seed chain at two maturities and new quotes at the second maturity."""
    seed = OptionChain(
        ttms=np.array([0.25, 1.0]), forwards=np.array([1.0, 1.0]) * scale,
        discfactors=np.array([0.99, 0.96]),
        strikes_ttms=(np.array([0.8, 0.9, 1.0, 1.1, 1.2]) * scale, np.array([0.7, 0.85, 1.0, 1.15, 1.4]) * scale),
        optiontypes_ttms=(np.array(["P", "P", "C", "C", "C"]), np.array(["P", "P", "C", "C", "C"])),
        ids=np.array(["3m", "1y"]))
    new = OptionChain.slice_to_chain(1.0, 1.03 * scale, np.array([0.6, 0.95, 1.03, 1.5, 2.0]) * scale,
                                     np.array(["P", "P", "C", "C", "C"]), 0.95)
    return seed, new


def put_grid(key, grid):
    put(f"{key}_edges", grid._plan.edges)
    put(f"{key}_evals", [grid.diagnostics.evaluations, grid.diagnostics.refinements])


def attempt(key, fn):
    """Store the values, or a failure flag when a prepared-grid check fails."""
    try:
        values = fn()
    except (fq.QuadratureError, ValueError):
        put(f"{key}_fail", [1.0])
        return
    if isinstance(values, tuple):
        values = np.r_[flat(values[0]), flat(values[1])]
    else:
        values = flat(values)
    put(key, values)


def section_prepared():
    cases = (
        ("ph", HestonPricer(), HESTON_SETS["h1"], 100.0, "v0", 0.06),
        ("pl", LogSVPricer(), LOGSV_SETS["alt"], 1.0, "sigma0", 0.35),
    )
    for tag, pricer, params, scale, state, other in cases:
        seed, new = prepared_chains(scale)
        sens = (lambda g, q, **kw: g.v0_sensitivity(q, **kw)) if tag == "ph" else \
            (lambda g, q, **kw: g.sigma0_sensitivity(q, **kw))
        grid = pricer.prepare_fourier(seed, params)
        put_grid(f"{tag}_prep", grid)
        attempt(f"{tag}_price_seed", lambda: grid.price_chain(seed))
        attempt(f"{tag}_price_state", lambda: grid.price_chain(seed, **{state: other}))
        attempt(f"{tag}_sens_seed", lambda: sens(grid, seed))
        attempt(f"{tag}_greeks_seed", lambda: grid.forward_greeks(seed))
        attempt(f"{tag}_price_new", lambda: grid.price_chain(new))
        attempt(f"{tag}_price_tight", lambda: grid.price_chain(seed, fourier={"price_atol": 1e-12}))
        risk = grid.refined_for(new, sensitivity_atol=1e-7, delta_atol=1e-7, gamma_atol=1e-7)
        put_grid(f"{tag}_risk", risk)
        attempt(f"{tag}_risk_price_new", lambda: risk.price_chain(new))
        attempt(f"{tag}_risk_sens_new", lambda: sens(risk, new, atol=1e-7))
        attempt(f"{tag}_risk_greeks_new", lambda: risk.forward_greeks(new, delta_atol=1e-7, gamma_atol=1e-7))
        attempt(f"{tag}_risk_price_seed", lambda: risk.price_chain(seed))
        tight = grid.refined_for(seed, fourier={"price_atol": 1e-9}, **{state: other})
        put_grid(f"{tag}_tight", tight)
        attempt(f"{tag}_tight_price", lambda: tight.price_chain(seed, fourier={"price_atol": 1e-9}, **{state: other}))
        # strike-aligned preparation tolerances transfer only to identical quotes
        aligned = pricer.prepare_fourier(seed, params, fourier={"price_atol": [np.full(5, 1e-7), np.full(5, 1e-7)]})
        put_grid(f"{tag}_aligned", aligned)
        attempt(f"{tag}_aligned_price_seed", lambda: aligned.price_chain(seed))
        attempt(f"{tag}_aligned_merge", lambda: aligned.price_chain(seed, fourier={"price_rtol": 0.0}))
        attempt(f"{tag}_aligned_merge_new", lambda: aligned.price_chain(new, fourier={"price_rtol": 0.0}))
    # inverse measure LogSV slice with inverse option codes
    params = LOGSV_SETS["alt"]
    inv = OptionChain.slice_to_chain(0.5, 1.0, np.array([0.8, 0.9, 1.0, 1.1, 1.2, 1.3]),
                                     np.array(["IP", "IP", "IC", "C", "P", "IC"]), 0.98)
    grid = LogSVPricer().prepare_fourier(inv, params, is_spot_measure=False)
    put_grid("pl_inv", grid)
    attempt("pl_inv_price", lambda: grid.price_chain(inv))
    attempt("pl_inv_greeks", lambda: grid.forward_greeks(inv, delta_atol=1e-4, gamma_atol=1e-4))


class TimeVaryingProvider1D:
    """Time-dependent 1-D coefficients used by the pde section."""

    is_time_dependent = True

    def evaluate(self, time, grid):
        from stochvolmodels.pde_solvers import PDE1DCoefficients
        vol = 0.2 + 0.1 * time + 0.05 * np.tanh(grid.nodes)
        variance = 0.5 * vol * vol
        return PDE1DCoefficients(variance, 0.03 - variance, np.full(grid.size, 0.02 + 0.01 * time))


def section_pde():
    from stochvolmodels.pde_solvers import (
        ADIConfig, ADIScheme, BoundaryCondition1D, BoundaryPair1D, BoundarySet2D, BoundarySide,
        DensityPolicy, Grid1D, PDE1DCoefficients, PDE1DSolver, PDE2DADISolver, PDE2DCoefficients,
        PDEDirection, StaticCoefficientProvider1D, StaticCoefficientProvider2D, TensorGrid2D,
        TimeStepConfig, CoefficientEvaluation,
    )
    from stochvolmodels.pricers.logsv_pde_pricer import LogSvPdePricer
    from stochvolmodels.pricers.local_vol_pde_pricer import LocalVolPdePricer
    from stochvolmodels.models.lsv.local_vol import LocalVolSurface, CoordinateSystem

    def diag1(key, sol):
        d = sol.diagnostics[-1]
        put(key, [d.mass if d.mass is not None else 0.0, d.expected_mass if d.expected_mass is not None else 0.0,
                  d.negative_mass if d.negative_mass is not None else 0.0, d.one_sided_nodes,
                  d.left_boundary_residual, d.right_boundary_residual])

    # 1-D forward heat equation (theta = 1)
    grid = Grid1D.uniform(-1.0, 1.0, 101)
    coefficients = PDE1DCoefficients.constant(grid.size, 0.02, 0.0, 0.0)
    sol = PDE1DSolver().solve(grid, StaticCoefficientProvider1D(coefficients), BoundaryPair1D.natural(),
                              PDEDirection.FORWARD, np.linspace(0.0, 0.25, 65), grid.project_delta(0.0),
                              save_times=(0.125,))
    put("pde1_heat_values", sol.values)
    put("pde1_heat_saved", sol.saved_states[0].values)
    diag1("pde1_heat_diag", sol)
    # 1-D backward Black call with Dirichlet boundaries (Crank-Nicolson)
    grid = Grid1D.concentrated(-2.0, 2.0, 201, center=0.0, scale=0.15)
    payoff = np.maximum(np.exp(grid.nodes) - 1.0, 0.0)
    coefficients = PDE1DCoefficients.constant(grid.size, 0.02, -0.02, 0.0)
    sol = PDE1DSolver(TimeStepConfig(theta=0.5)).solve(
        grid, StaticCoefficientProvider1D(coefficients), BoundaryPair1D.dirichlet(0.0, payoff[-1]),
        PDEDirection.BACKWARD, np.linspace(0.0, 0.5, 129), payoff)
    put("pde1_black_values", sol.values)
    # 1-D backward with time-dependent coefficients and linear extrapolation
    sol = PDE1DSolver(TimeStepConfig(theta=0.5, coefficient_evaluation=CoefficientEvaluation.STEP_START)).solve(
        grid, TimeVaryingProvider1D(), BoundaryPair1D.linear_extrapolation(), PDEDirection.BACKWARD,
        np.linspace(0.0, 1.0, 41), payoff)
    put("pde1_linear_values", sol.values)
    diag1("pde1_linear_diag", sol)
    # 1-D forward with discount and a strong drift (monotone fallback), renormalized
    grid = Grid1D.concentrated(-1.5, 1.5, 61, center=0.1, scale=0.3)
    coefficients = PDE1DCoefficients(np.full(61, 0.001), 2.0 * np.sin(3 * grid.nodes), np.full(61, 0.05))
    for renorm in (False, True):
        sol = PDE1DSolver(TimeStepConfig(theta=0.7), DensityPolicy(renormalize=renorm)).solve(
            grid, StaticCoefficientProvider1D(coefficients), BoundaryPair1D.natural(), PDEDirection.FORWARD,
            np.linspace(0.0, 0.3, 31), grid.project_delta(0.1))
        put(f"pde1_drift_values_{int(renorm)}", sol.values)
        diag1(f"pde1_drift_diag_{int(renorm)}", sol)

    # 2-D forward Gaussian with covariance (Douglas, theta 0.5) on a small grid
    grid = TensorGrid2D(Grid1D.uniform(-1.0, 1.0, 41), Grid1D.uniform(-1.0, 1.0, 31))
    coefficients = PDE2DCoefficients.constant(grid.shape, 0.02, 0.01, 0.045, -0.02, -0.03, 0.0)
    natural = BoundarySet2D(BoundaryPair1D.natural(), BoundaryPair1D.natural())
    for scheme in ADIScheme:
        sol = PDE2DADISolver(ADIConfig(scheme=scheme)).solve(
            grid, StaticCoefficientProvider2D(coefficients), natural, PDEDirection.FORWARD,
            0.1 * np.linspace(0.0, 1.0, 17) ** 2, grid.project_delta(0.0, 0.0))
        d = sol.diagnostics[-1]
        put(f"pde2_fwd_{scheme.value}", sol.values.ravel())
        put(f"pde2_fwd_diag_{scheme.value}", [d.mass, d.mean_x, d.mean_y, d.variance_x, d.variance_y,
                                               d.covariance_xy, d.x_left_boundary_rate])
    # 2-D forward with discount on a nonuniform grid
    grid = TensorGrid2D(Grid1D.concentrated(-1.0, 1.2, 37, 0.0, 0.3), Grid1D.concentrated(0.0, 2.0, 29, 0.5, 0.4))
    xm, ym = grid.x_mesh, grid.y_mesh
    coefficients = PDE2DCoefficients(0.5 * ym**2 * 0.3, -0.5 * ym**2 * 0.3 + 0.01, 0.2 * ym**2 + 0.01,
                                     1.5 * (0.5 - ym), -0.2 * ym**2 * 0.5, 0.03 + 0.01 * xm**2)
    for scheme in ADIScheme:
        sol = PDE2DADISolver(ADIConfig(theta=0.6, scheme=scheme)).solve(
            grid, StaticCoefficientProvider2D(coefficients), natural, PDEDirection.FORWARD,
            np.linspace(0.0, 0.5, 21), grid.project_delta(0.1, 0.5))
        d = sol.diagnostics[-1]
        put(f"pde2_disc_{scheme.value}", sol.values.ravel())
        put(f"pde2_disc_diag_{scheme.value}", [d.mass, d.expected_mass, d.negative_mass, d.one_sided_x_nodes,
                                                d.one_sided_y_nodes])
        # backward with Dirichlet x and linear-extrapolation y boundaries
        payoff = np.maximum(np.exp(xm) - 1.0, 0.0) * (1.0 + 0.1 * ym)
        bounds = BoundarySet2D(BoundaryPair1D(BoundaryCondition1D.dirichlet(0.0, BoundarySide.LEFT),
                                              BoundaryCondition1D.linear_extrapolation(BoundarySide.RIGHT)),
                               BoundaryPair1D.linear_extrapolation())
        sol = PDE2DADISolver(ADIConfig(theta=0.6, scheme=scheme)).solve(
            grid, StaticCoefficientProvider2D(coefficients), bounds, PDEDirection.BACKWARD,
            np.linspace(0.0, 0.5, 21), payoff)
        put(f"pde2_back_{scheme.value}", sol.values.ravel())

    # LogSV forward-density pricer
    maturity = 7.0 / 365.0
    strikes = np.array([95.0, 100.0, 105.0])
    kinds = np.array(["P", "C", "C"])
    chain = OptionChain(ttms=np.array([maturity]), forwards=np.array([100.0]), discfactors=np.array([0.98]),
                        strikes_ttms=(strikes,), optiontypes_ttms=(kinds,), ids=np.array(["1w"]))
    params = LogSvParams(sigma0=0.2, theta=0.2, kappa1=2.0, kappa2=2.0, beta=-0.5, volvol=0.7)
    grid = TensorGrid2D(Grid1D.concentrated(-0.8, 0.8, 121, 0.0, 0.2 * np.sqrt(maturity)),
                        Grid1D.concentrated(0.0, 0.8, 61, 0.2, 0.05))
    res = LogSvPdePricer(grid=grid, steps_per_interval=64).price_chain_detailed(chain, params)
    e = res.expiries[0]
    put("pde_logsv_week", res.prices[0])
    put("pde_logsv_week_diag", [e.mass, e.normalized_forward, e.negative_mass, e.max_parity_error,
                                e.boundary_mass.absolute_total, res.peak_negative_mass])
    chain2 = OptionChain(ttms=np.array([0.25, 1.0]), forwards=np.array([100.0, 102.0]),
                         discfactors=np.array([0.99, 0.96]),
                         strikes_ttms=(np.array([85.0, 100.0, 115.0]), np.array([70.0, 100.0, 140.0])),
                         optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "P", "C"])),
                         ids=np.array(["3m", "1y"]))
    params = LogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=3.0, beta=-0.4, volvol=0.9)
    pricer = LogSvPdePricer(steps_per_interval=[48, 32])
    res = pricer.price_chain_detailed(chain2, params)
    from stochvolmodels.pricers.logsv_pde_pricer import _default_grid
    g = _default_grid(params, chain2)
    put("pde_logsv_grid", np.r_[g.x.nodes, g.y.nodes])
    put("pde_logsv_chain", flat(res.prices))
    put("pde_logsv_chain_iv", flat(res.implied_vols))
    put("pde_logsv_chain_diag", [v for e in res.expiries for v in
                                 (e.mass, e.normalized_forward, e.negative_mass, e.max_parity_error)])

    # local-volatility pricer: two buckets, default grid and start-up; level coordinates
    axis = Grid1D.uniform(-0.5, 0.5, 5)
    surface = LocalVolSurface(np.array([0.25, 1.0]), axis,
                              np.array([[0.30, 0.25, 0.22, 0.21, 0.22], [0.28, 0.24, 0.21, 0.20, 0.205]]))
    chain3 = OptionChain(ttms=np.array([0.5, 1.0]), forwards=np.array([100.0, 101.0]),
                         discfactors=np.array([0.98, 0.95]),
                         strikes_ttms=(np.array([80.0, 100.0, 120.0]), np.array([75.0, 101.0, 130.0])),
                         optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])),
                         ids=np.array(["6m", "1y"]))
    for theta in (None, 0.5):
        res = LocalVolPdePricer(steps_per_interval=40, theta=theta).price_chain_detailed(chain3, surface)
        tag = "start" if theta is None else "cn"
        put(f"pde_lv_{tag}", flat(res.prices))
        put(f"pde_lv_{tag}_diag", [v for e in res.expiries for v in
                                   (e.mass, e.normalized_forward, e.negative_mass, e.max_parity_error)] +
            [res.peak_negative_mass, len(res.steps)])
    level_axis = Grid1D(100.0 * np.exp(np.linspace(-0.6, 0.6, 7)))
    level = LocalVolSurface(np.array([1.0]), level_axis, np.full((1, 7), 0.2) + 0.05 * np.linspace(1, -1, 7)[None, :],
                            CoordinateSystem.LEVEL)
    chain4 = OptionChain(ttms=np.array([0.5, 1.0]), forwards=np.array([100.0, 100.0]),
                         discfactors=np.array([0.98, 0.95]),
                         strikes_ttms=(np.array([90.0, 100.0, 110.0]), np.array([80.0, 100.0, 125.0])),
                         optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])),
                         ids=np.array(["6m", "1y"]))
    res = LocalVolPdePricer(steps_per_interval=40).price_chain_detailed(chain4, level)
    put("pde_lv_level", flat(res.prices))


def section_jumps():
    from collections import namedtuple
    from scipy.special import pdtrc
    from stochvolmodels.pde_solvers import (
        ADIConfig, BoundaryPair1D, BoundarySet2D, Grid1D, PDE1DCoefficients, PDE1DSolver, PDE2DADISolver,
        PDE2DCoefficients, PDEDirection, StaticCoefficientProvider1D, StaticCoefficientProvider2D,
        TensorGrid2D, TimeStepConfig, TranslationJump, JumpCoordinate, ExponentialJumpKernel,
        ExponentialJumpProcess, apply_common_exponential_jump, strang_split_step,
        log_forward_jump_compensator,
    )
    from stochvolmodels.pde_solvers.jumps import _poisson_weights
    from stochvolmodels.pde_solvers.operators_1d import Operator1D
    from stochvolmodels.pde_solvers._prepared_forward import PreparedForwardSteps
    F, B = PDEDirection.FORWARD, PDEDirection.BACKWARD

    put("jump_pdtrc", [pdtrc(k, m) for k, m in ((0, 0.3), (3, 0.3), (5, 5.0), (12, 5.0), (40, 37.2), (80, 37.2))])
    for i, m in enumerate((0.0, 0.36, 5.0, 37.2)):
        w, tail = _poisson_weights(m, 1e-14, 10000)
        put(f"jump_weights_{i}", np.r_[len(w), tail, w])
    put("jump_compensator", [log_forward_jump_compensator(0.9, -0.35), log_forward_jump_compensator(2.0, 1e-7)])

    grid = Grid1D.concentrated(-3.0, 3.0, 121, 0.2, 0.5)
    density = np.exp(-0.5 * (grid.nodes / 0.3) ** 2)
    payoff = np.maximum(np.exp(grid.nodes) - 1.0, 0.0)
    jump = TranslationJump(grid, 0.9, -0.35)
    for tag, v, d in (("fwd", density, F), ("bwd", payoff, B)):
        r = jump.poisson_step(v, d, 0.8)
        dg = r.diagnostics
        put(f"jump_translation_{tag}", r.values)
        put(f"jump_translation_{tag}_diag", [dg.poisson_terms, dg.truncated_probability,
                                             dg.mass_change or 0.0, dg.first_moment_change or 0.0,
                                             dg.lower_boundary_mass_change or 0.0, dg.negative_mass or 0.0])
    level = Grid1D(np.linspace(0.0, 3.0, 61))
    lj = TranslationJump(level, 1.5, 0.2, JumpCoordinate.LEVEL_MULTIPLICATIVE)
    put("jump_level_explicit", lj.explicit_step(np.exp(-level.nodes), F, 0.5).values)
    put("jump_level_translate_bwd", lj.translation_step(level.nodes ** 2, B).values)
    tensor = TensorGrid2D(Grid1D.uniform(-1.0, 1.0, 9), grid)
    tv = np.outer(np.linspace(1.0, 2.0, 9), density)
    put("jump_tensor_y", jump.poisson_step_tensor(tv, tensor, axis=1, direction=F, step_size=0.3).ravel())
    put("jump_tensor_gen", jump.apply_tensor_generator(tv, tensor, axis=1, direction=B).ravel())

    for side in ("down", "up"):
        for exterior in ("clamp", "zero"):
            k = ExponentialJumpKernel(grid, 4.0, side=side, exterior=exterior)
            put(f"jump_kernel_{side}_{exterior}", np.r_[k.apply(payoff, B), k.apply(density, F),
                                                        k.exterior_mass(density)])
    gx = Grid1D.concentrated(-1.0, 1.0, 11, 0.0, 0.4)
    gy = Grid1D.uniform(0.0, 2.0, 7)
    kx = ExponentialJumpKernel(gx, 3.0, side="down", exterior="zero")
    ky = ExponentialJumpKernel(gy, 5.0, side="up", exterior="clamp")
    v2 = np.outer(np.exp(-gx.nodes ** 2), 1.0 + gy.nodes)
    put("jump_common", np.r_[apply_common_exponential_jump(v2, kx, ky, F).ravel(),
                             apply_common_exponential_jump(v2, kx, ky, B).ravel()])

    # exponential jumps in the 1-D solver
    kd = ExponentialJumpKernel(grid, 6.0, side="down", exterior="zero")
    process = ExponentialJumpProcess(grid, x_kernel=kd, x_intensity=1.2)
    coefficients = PDE1DCoefficients.constant(grid.size, 0.02, -0.02 + 1.2 * (1 - 6.0 / 7.0), 0.01)
    provider = StaticCoefficientProvider1D(coefficients)
    sol = PDE1DSolver(TimeStepConfig(theta=0.5)).solve(grid, provider, BoundaryPair1D.natural(), F,
                                                       np.linspace(0.0, 0.5, 21), grid.project_delta(0.0),
                                                       jump=process)
    d = sol.diagnostics[-1]
    put("jump_solver1_fwd", np.r_[sol.values, d.jump_killed_mass, d.jump_truncated_probability, d.expected_mass])
    sol = PDE1DSolver(TimeStepConfig(theta=0.5)).solve(grid, provider, BoundaryPair1D.dirichlet(0.0, payoff[-1]), B,
                                                       np.linspace(0.0, 0.5, 21), payoff, jump=process)
    put("jump_solver1_bwd", sol.values)
    # exponential jumps in the 2-D solver, common and individual clocks
    tg = TensorGrid2D(gx, gy)
    kyz = ExponentialJumpKernel(gy, 5.0, side="up", exterior="zero")
    process2 = ExponentialJumpProcess(tg, x_kernel=kx, x_intensity=0.7, y_kernel=kyz, y_intensity=0.4,
                                      common_intensity=0.5)
    coefficients = PDE2DCoefficients.constant(tg.shape, 0.03, -0.01, 0.05, 0.02, 0.01, 0.02)
    natural = BoundarySet2D(BoundaryPair1D.natural(), BoundaryPair1D.natural())
    sol = PDE2DADISolver(ADIConfig(theta=0.6)).solve(tg, StaticCoefficientProvider2D(coefficients), natural, F,
                                                     np.linspace(0.0, 0.4, 11), tg.project_delta(0.0, 1.0),
                                                     jump=process2)
    d = sol.diagnostics[-1]
    put("jump_solver2_fwd", np.r_[sol.values.ravel(), d.jump_killed_mass, d.jump_truncated_probability,
                                  d.expected_mass, d.mass])
    sol = PDE2DADISolver(ADIConfig(theta=0.6)).solve(tg, StaticCoefficientProvider2D(coefficients), natural, B,
                                                     np.linspace(0.0, 0.4, 11), v2, jump=process2)
    put("jump_solver2_bwd", sol.values.ravel())
    # forward fixed x jump in the 2-D solver
    FixedJump = namedtuple("FixedJump", "intensity jump_size")
    for i, disc in enumerate((0.0, 0.02)):
        coefficients = PDE2DCoefficients.constant(tg.shape, 0.03, -0.01, 0.05, 0.02, 0.01, disc)
        sol = PDE2DADISolver(ADIConfig(theta=0.6)).solve(tg, StaticCoefficientProvider2D(coefficients), natural, F,
                                                         np.linspace(0.0, 0.4, 11), tg.project_delta(0.1, 1.0),
                                                         forward_x_jump=FixedJump(1.3, -0.15))
        d = sol.diagnostics[-1]
        put(f"jump_fixed_x_{i}", np.r_[sol.values.ravel(), d.jump_clamped_mass, d.expected_mass])
    # prepared forward steps and a Strang split step
    coefficients = PDE1DCoefficients.constant(grid.size, 0.02, -0.02, 0.0)
    steps = PreparedForwardSteps(grid, StaticCoefficientProvider1D(coefficients), BoundaryPair1D.natural())
    state = np.array(grid.project_delta(0.0))
    peak = steps.advance(np.r_[0.0, 0.01, 0.02, 0.05, 0.08, 0.11], 0.5, state)
    put("jump_prepared_forward", np.r_[state, peak])
    op = Operator1D.build(grid, coefficients, BoundaryPair1D.natural())

    def diffusion(v, direction, h):
        return v + h * op.generator(direction).apply(v)

    put("jump_strang", strang_split_step(density, F, 0.05, jump, diffusion))


def section_lsv():
    from stochvolmodels.pde_solvers import Grid1D, TensorGrid2D
    from stochvolmodels.models.lsv import LeverageSurface, LeverageExtrapolation, FixedLogForwardJump, LSVModel
    from stochvolmodels.models.lsv.local_vol import (
        LocalVolFamily, ParametricLocalVolFormula, LocalVolSurface)
    from stochvolmodels.pricers.logsv_pde_pricer import LogSvPdePricer, _default_grid
    from stochvolmodels.pricers.local_vol_pde_pricer import LocalVolPdePricer

    # leverage surface: bucket selection and clamped interpolation
    axis = Grid1D.uniform(-1.0, 1.0, 5)
    surface = LeverageSurface(np.array([0.25, 1.0]), axis,
                              np.array([[1.3, 1.1, 1.0, 0.95, 0.9], [1.2, 1.05, 1.0, 0.97, 0.94]]))
    points = np.array([-1.5, -0.3, 0.0, 0.45, 1.2])
    put("lsv_surface_eval", np.concatenate([surface.evaluate(t, points) for t in (0.0, 0.25, 0.3, 2.0)]))

    # model queries and continuous coefficients with a jump compensator
    pb = backbone_params()
    jump = FixedLogForwardJump(intensity=0.6, jump_size=-0.12)
    model = LSVModel.from_params(pb, surface, jump=jump)
    times = (0.0, 0.1, 0.2, 0.25, 0.6, 1.5, 3.0)
    put("lsv_knots", model.time_knots)
    put("lsv_scale", [model.volatility_scale(t) for t in times])
    put("lsv_max_loading", [model.max_return_loading(t) for t in times])
    put("lsv_loading", np.concatenate([model.return_loading(t, points) for t in (0.2, 0.6, 3.0)]))
    put("lsv_compensator", [jump.compensator])
    small = TensorGrid2D(Grid1D.uniform(-1.0, 1.0, 5), Grid1D(np.array([0.0, 0.2, 0.4, 0.8])))
    c = model.continuous_coefficients(0.6, small)
    put("lsv_coefficients", np.concatenate([np.broadcast_to(a, small.shape).ravel() for a in
                                            (c.variance_x, c.drift_x, c.variance_y, c.drift_y,
                                             c.covariance_xy)]))

    chain = OptionChain(ttms=np.array([0.25, 1.0]), forwards=np.array([100.0, 102.0]),
                        discfactors=np.array([0.99, 0.96]),
                        strikes_ttms=(np.array([85.0, 100.0, 115.0]), np.array([70.0, 100.0, 140.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "P", "C"])),
                        ids=np.array(["3m", "1y"]))
    params = LogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=3.0, beta=-0.4, volvol=0.9)

    def pde_case(key, pricer, prm, grid_of=None):
        res = pricer.price_chain_detailed(chain, prm)
        put(f"{key}_prices", flat(res.prices))
        put(f"{key}_diag", [v for e in res.expiries for v in
                            (e.mass, e.normalized_forward, e.negative_mass, e.max_parity_error,
                             e.boundary_mass.absolute_total)] +
            [res.peak_negative_mass, len(res.steps)])
        clamped = [d.jump_clamped_mass for d in res.steps if d.jump_clamped_mass is not None]
        put(f"{key}_clamped", [float(np.sum(clamped)) if clamped else 0.0])

    # unit leverage: the LSV path reproduces the plain LogSV solve
    pde_case("lsv_unit", LogSvPdePricer(steps_per_interval=[40, 24]), LSVModel.from_params(params))
    # backbone only, default grid with first/last loadings
    prm = LogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=3.0, beta=-0.4, volvol=0.9)
    prm.set_vol_backbone(pd.Series([1.15, 0.9, 1.05], index=[0.1, 0.5, 2.0]))
    lsv = LSVModel.from_params(prm)
    first, last = chain.ttms[0], chain.ttms[-1]
    knots = lsv.time_knots
    ends = np.union1d(knots[(knots > 0) & (knots < last)], [first, last])
    loadings = np.array([lsv.max_return_loading(t) for t in ends])
    g = _default_grid(lsv.dynamics.params, chain, loadings.max(), None,
                      first_return_loading=loadings[ends <= first].max())
    put("lsv_backbone_grid", np.r_[g.x.nodes, g.y.nodes])
    pde_case("lsv_backbone", LogSvPdePricer(steps_per_interval=[32, 24]), lsv)
    # time-dependent leverage surface with backbone on an explicit grid
    lev = LeverageSurface(np.array([0.1, 0.5, 1.0]), Grid1D.uniform(-1.5, 1.5, 7),
                          np.array([[1.25, 1.15, 1.05, 1.0, 0.96, 0.93, 0.9],
                                    [1.2, 1.1, 1.03, 1.0, 0.97, 0.95, 0.93],
                                    [1.15, 1.08, 1.02, 1.0, 0.98, 0.96, 0.95]]))
    grid = TensorGrid2D(Grid1D.concentrated(-2.0, 2.0, 81, 0.0, 0.2),
                        Grid1D.concentrated(0.0, 2.0, 51, 0.4, 0.1))
    pde_case("lsv_surface", LogSvPdePricer(grid=grid, steps_per_interval=20, quadratic_start=False),
             LSVModel.from_params(prm, lev))
    # fixed log-forward jump with the jump-extended default grid
    jumpy = LSVModel.from_params(params, jump=FixedLogForwardJump(intensity=0.8, jump_size=-0.15))
    g = _default_grid(params, chain, 1.0, jumpy.jump)
    put("lsv_jump_grid", np.r_[g.x.nodes, g.y.nodes])
    pde_case("lsv_jump", LogSvPdePricer(steps_per_interval=[32, 24]), jumpy)

    # parametric local-volatility formulas and a surface built from them
    x = np.array([-0.8, -0.2, 0.0, 0.3, 0.9])
    formulas = {
        "flat": ParametricLocalVolFormula(LocalVolFamily.FLAT, (0.25,)),
        "skew": ParametricLocalVolFormula(LocalVolFamily.SKEW, (0.25, -2.0), weight=0.3),
        "smile": ParametricLocalVolFormula(LocalVolFamily.SMILE, (0.2, 1.5)),
        "product": ParametricLocalVolFormula(LocalVolFamily.PRODUCT, (0.22, -1.5, 1.2)),
        "wing": ParametricLocalVolFormula(LocalVolFamily.WING, (0.2, -0.1, 0.15, 0.3, 0.1)),
    }
    for name, f in formulas.items():
        put(f"plv_{name}", np.r_[f.evaluate(x), f.half_variance(x)])
    lv_axis = Grid1D.uniform(-1.0, 1.0, 9)
    lv = LocalVolSurface.from_parametric_slices(np.array([0.5, 1.0]), lv_axis,
                                                (formulas["skew"], formulas["product"]))
    put("plv_surface", lv.values)
    chain3 = OptionChain(ttms=np.array([0.5, 1.0]), forwards=np.array([100.0, 101.0]),
                         discfactors=np.array([0.98, 0.95]),
                         strikes_ttms=(np.array([80.0, 100.0, 120.0]), np.array([75.0, 101.0, 130.0])),
                         optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])),
                         ids=np.array(["6m", "1y"]))
    res = LocalVolPdePricer(steps_per_interval=40).price_chain_detailed(chain3, lv)
    put("plv_prices", flat(res.prices))


def section_terminal():
    from scipy.special import betainc, roots_genlaguerre
    import stochvolmodels.models.tdist.distribution as td
    from stochvolmodels.pricers.tdist.analytics import compute_vanilla_price_tdist, infer_implied_vol_tdist
    from stochvolmodels.pricers.tdist_pricer import TdistPricer, TdistParams, TdistTerminalModel
    from stochvolmodels.models.inverse_gamma import InverseGammaNormalParams, InverseGammaNormalTerminalModel
    from stochvolmodels.pricers.inverse_gamma_pricer import InverseGammaNormalPricer
    from stochvolmodels.data.option_chain import OptionSlice

    put("tdist_betainc", [betainc(a, b, x) for a, b, x in
                          ((2.25, 0.5, 0.3), (1.5, 0.5, 0.97), (5.0, 0.5, 0.001), (2.0, 3.0, 0.6), (10.0, 0.5, 0.999))])
    xs = (-1.2, -0.3, 0.0, 0.15, 0.8)
    for nu in (2.5, 4.5, 10.0):
        put(f"tdist_law_{nu}", [f(x, mu=0.05, vol=0.3, nu=nu, ttm=0.5) for f in
                                (td.pdf_tdist, td.cdf_tdist, td.cum_mean_tdist) for x in xs])
    cases = ((0.0, 0.2, 3.0, 0.25), (0.03, 0.5, 4.5, 1.0), (0.05, 1.2, 2.5, 2.0), (-0.01, 0.8, 8.0, 0.5))
    put("tdist_drift", [td.imply_drift_tdist(rf_rate=r, vol=v, nu=n, ttm=t) for r, v, n, t in cases])
    put("tdist_default", [td.compute_default_prob_tdist(ttm=t, vol=v, nu=n, rf_rate=r) for r, v, n, t in cases])
    put("tdist_forward", [td.compute_forward_tdist(100.0, ttm=t, vol=v, nu=n, rf_rate=r) for r, v, n, t in cases])
    strikes = np.array([60.0, 90.0, 100.0, 110.0, 150.0])
    vals = []
    for r, v, n, t in cases:
        for ot in ("C", "P"):
            vals.extend(compute_vanilla_price_tdist(spot=100.0, strikes=strikes, ttm=t, vol=v, nu=n,
                                                    optiontypes=np.array([ot] * 5), rf_rate=r))
    put("tdist_prices", vals)
    put("tdist_prices_flat", compute_vanilla_price_tdist(spot=100.0, strikes=strikes, ttm=1.0, vol=0.4, nu=4.0,
                                                         optiontypes=np.array(["C", "P", "C", "P", "C"]),
                                                         rf_rate=0.02, is_compute_risk_neutral_mu=False))
    put("tdist_ivs", [infer_implied_vol_tdist(spot=100.0, ttm=0.5, strike=k, given_price=p, rf_rate=0.01,
                                              optiontype=ot, nu=4.5)
                      for k, p, ot in ((90.0, 3.0, "P"), (100.0, 9.0, "C"), (120.0, 2.5, "C"))])
    chain = OptionChain(ttms=np.array([0.25, 1.0]), forwards=np.array([100.0, 101.0]),
                        discfactors=np.array([0.995, 0.97]),
                        strikes_ttms=(np.array([80.0, 100.0, 120.0]), np.array([70.0, 100.0, 140.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "P", "C"])),
                        ids=np.array(["3m", "1y"]))
    params = TdistParams(drift=0.02, vol=0.35, nu=4.0, ttm=1.0)
    put("tdist_chain", flat(TdistPricer().price_chain(chain, params)))
    put("tdist_chain_iv", flat(TdistPricer().compute_model_ivols_for_chain(chain, params)))
    rate = 0.03
    d = td.imply_drift_tdist(rf_rate=rate, vol=0.4, nu=5.0, ttm=0.5)
    tm = TdistTerminalModel(TdistParams(drift=d, vol=0.4, nu=5.0, ttm=0.5))
    sl = OptionSlice(ttm=0.5, forward=100.0, strikes=np.array([70.0, 95.0, 100.0, 130.0]),
                     optiontypes=np.array(["P", "P", "C", "C"]), id="6m", discfactor=np.exp(-rate * 0.5))
    put("tdist_terminal", np.r_[tm.price_european(sl), tm.implied_vols(sl)])
    btc = get_btc_test_chain_data()
    fits = TdistPricer().calibrate_model_params_to_chain(btc)
    put("tdist_calib", [v for p in fits.values() for v in (p.vol, p.nu, p.drift)])

    # inverse gamma / normal
    for n, a in ((8, 0.5), (40, 2.0), (256, 1.5), (256, 4.0)):
        x, w = roots_genlaguerre(n, a)
        put(f"ig_rule_{n}_{a}", np.r_[x, w / w.sum()])
    for key, prm in (("a", InverseGammaNormalParams(alpha=3.0, beta=0.08, c=1.0, q=-0.5, ttm=1.0)),
                     ("b", InverseGammaNormalParams(alpha=1.8, beta=0.02, c=0.6, q=0.3, ttm=0.25)),
                     ("c", InverseGammaNormalParams(alpha=6.0, beta=0.5, c=0.3, q=0.0, ttm=2.0))):
        m = InverseGammaNormalTerminalModel(prm)
        df = np.exp(-0.02 * prm.ttm)
        sl = OptionSlice(ttm=prm.ttm, forward=100.0, strikes=np.array([50.0, 80.0, 100.0, 100.0, 125.0, 200.0]),
                         optiontypes=np.array(["P", "P", "C", "P", "C", "C"]), id="s", discfactor=df)
        put(f"ig_model_{key}", np.r_[m.martingale_shift(discfactor=df), m.default_probability(discfactor=df),
                                     m.mean_mixing_variance, m.price_european(sl), m.implied_vols(sl)])
    prm = InverseGammaNormalParams(alpha=3.0, beta=0.08, c=1.0, q=-0.5, ttm=1.0)
    ch = OptionChain(ttms=np.array([1.0]), forwards=np.array([100.0]), discfactors=np.array([0.97]),
                     strikes_ttms=(np.array([70.0, 100.0, 130.0]),), optiontypes_ttms=(np.array(["P", "C", "C"]),),
                     ids=np.array(["1y"]))
    put("ig_chain", flat(InverseGammaNormalPricer().price_chain(ch, prm, quadrature_order=64)))


def section_hawkes():
    import time
    from stochvolmodels.pricers.hawkes_jd_pricer import (
        HawkesJDPricer, HawkesJDParams, hawkesjd_forwards_under_risk_kernel, simulate_hawkesjd_terminal,
        hawkesjd_mc_chain_pricer)
    chain = OptionChain(ttms=np.array([1.0 / 52.0, 0.25]), forwards=np.array([100.0, 101.0]),
                        discfactors=np.array([0.999, 0.99]),
                        strikes_ttms=(np.array([90.0, 100.0, 110.0]), np.array([70.0, 100.0, 140.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "P", "C"])),
                        ids=np.array(["1w", "3m"]))
    params = HawkesJDParams()
    t0 = time.time()
    pricer = HawkesJDPricer()
    put("hawkes_prices", flat(pricer.price_chain(chain, params)))
    put("hawkes_ivs", flat(pricer.compute_model_ivols_for_chain(chain, params)))
    print("hawkes price time", time.time() - t0)
    put("hawkes_conds", [params.jump1_cond, params.jump2_cond, params.compensator_p, params.compensator_m])
    gp = HawkesJDParams(sigma=0.5, risk_premia_gamma=0.4)
    norm, fwd = hawkesjd_forwards_under_risk_kernel(gp, 0.4, chain.ttms, chain.forwards)
    put("hawkes_kernel_forwards", np.r_[norm, fwd])
    put("hawkes_gamma_prices", flat(pricer.price_chain(chain, gp)))
    put("hawkes_gamma_ivs", flat(pricer.compute_model_ivols_for_chain(chain, gp)))
    np.random.seed(7)
    n = 64
    x, lp, lm = simulate_hawkesjd_terminal(ttm=0.02, x0=np.zeros(n), lambda_p0=params.lambda_p * np.ones(n),
                                           lambda_m0=params.lambda_m * np.ones(n), mu=params.mu, sigma=params.sigma,
                                           shift_p=params.shift_p, mean_p=params.mean_p, shift_m=params.shift_m,
                                           mean_m=params.mean_m, theta_p=params.theta_p, kappa_p=params.kappa_p,
                                           beta1_p=params.beta1_p, beta2_p=params.beta2_p, theta_m=params.theta_m,
                                           kappa_m=params.kappa_m, beta1_m=params.beta1_m, beta2_m=params.beta2_m,
                                           nb_path=n)
    put("hawkes_mc_terminal", np.r_[x, lp, lm])
    np.random.seed(11)
    small = OptionChain(ttms=np.array([0.01, 0.03]), forwards=np.array([100.0, 100.0]),
                        discfactors=np.array([1.0, 0.999]),
                        strikes_ttms=(np.array([95.0, 100.0, 105.0]), np.array([90.0, 100.0, 110.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])),
                        ids=np.array(["a", "b"]))
    pr, se = hawkesjd_mc_chain_pricer(ttms=small.ttms, forwards=small.forwards, discfactors=small.discfactors,
                                      strikes_ttms=small.strikes_ttms, optiontypes_ttms=small.optiontypes_ttms,
                                      nb_path=500, **params.to_dict())
    put("hawkes_mc_chain", np.r_[flat(pr), flat(se)])


def section_regime():
    import time
    from stochvolmodels.models.regime_logsv.params import (
        RegimeSwitchLogSvParams, RegimeLogSvDynamics, RegimeTransition, CrraRiskPremia, EquilibriumClosure,
        RegimeRiskPremiaScales)
    from stochvolmodels.models.regime_logsv.equilibrium import (
        solve_regime_switch_equilibrium, evaluate_risk_neutral_state)
    from stochvolmodels.pricers.regime_switch_logsv_pricer import (
        compute_regime_switch_log_mgf_grid, regime_switch_logsv_chain_pricer, RegimeSwitchLogSVPricer)
    from stochvolmodels.models.logsv.affine_expansion import ExpansionOrder
    import stochvolmodels.utils.mgf_pricer as mgfp

    def params_for(closure, utility_power=-0.5, horizon=3.0):
        common = dict(kappa1=2.6949, kappa2=10.0107, beta=-1.5082, volvol=0.8503)
        return RegimeSwitchLogSvParams(
            sigma0=0.15,
            regimes=(RegimeLogSvDynamics(theta=0.15, **common), RegimeLogSvDynamics(theta=0.225, **common)),
            transitions=(RegimeTransition(intensity=0.10, mean_log_jump=-0.25 / 0.75),
                         RegimeTransition(intensity=1.00, mean_log_jump=0.15 / 1.15)),
            risk_premia=CrraRiskPremia(utility_power=utility_power, agent_horizon=horizon, closure=closure))

    for tag, closure in (("lin", EquilibriumClosure.LOG_LINEAR), ("quad", EquilibriumClosure.LOG_QUADRATIC)):
        prm = params_for(closure)
        eq = solve_regime_switch_equilibrium(prm)
        put(f"regime_eq_{tag}", np.concatenate([eq.coefficients(h).ravel() for h in (0.0, 0.37, 1.5, 3.0)]))
        sig = np.array([0.08, 0.15, 0.3])
        vals = []
        for r in (0, 1):
            st = evaluate_risk_neutral_state(prm, eq, 2.2, sig, r)
            vals.extend(np.r_[st.volatility_drift, st.transition_intensity, st.mean_log_jump,
                              st.arithmetic_jump_mean, st.volatility_loading, st.log_timing_ratio])
        put(f"regime_state_{tag}", vals)
    prm = params_for(EquilibriumClosure.LOG_LINEAR)
    eq = solve_regime_switch_equilibrium(prm)
    phi = mgfp.get_phi_grid(is_spot_measure=True, max_phi=9, vol_scaler=0.15 * np.sqrt(0.25))
    for order in (ExpansionOrder.FIRST, ExpansionOrder.SECOND):
        lm = compute_regime_switch_log_mgf_grid(prm, 0.25, phi, equilibrium=eq, expansion_order=order)
        put(f"regime_mgf_{order.name.lower()}", np.r_[lm.real.ravel(), lm.imag.ravel()])
    sc = RegimeRiskPremiaScales(equity_brownian=0.5, orthogonal_brownian=1.2, timing=0.0, tail=0.7)
    lm = compute_regime_switch_log_mgf_grid(prm, 0.5, phi, equilibrium=eq, scales=sc)
    put("regime_mgf_scaled", np.r_[lm.real.ravel(), lm.imag.ravel()])
    chain = OptionChain(ttms=np.array([1.0 / 12.0, 0.5]), forwards=np.array([100.0, 100.5]),
                        discfactors=np.array([0.998, 0.985]),
                        strikes_ttms=(np.array([90.0, 100.0, 108.0]), np.array([75.0, 100.0, 120.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "P", "C"])),
                        ids=np.array(["1m", "6m"]))
    t0 = time.time()
    g, st_ = regime_switch_logsv_chain_pricer(prm, chain.ttms, chain.forwards, chain.discfactors, chain.strikes_ttms,
                                              chain.optiontypes_ttms, equilibrium=eq, max_phi=201)
    print("regime chain time", time.time() - t0)
    put("regime_chain", np.r_[flat(g), flat(st_)])
    res = RegimeSwitchLogSVPricer().compute_state_conditional_prices_with_vols(chain, prm, max_phi=201)
    put("regime_chain_ivs", np.r_[flat(res.growth_implied_vols), flat(res.stress_implied_vols)])


def section_discrete():
    from stochvolmodels.models.tgarch import TgarchParams, TgarchModel, derive_tgarch_limit_params
    from stochvolmodels.models.tgarch.simulation import _step_grid, _exact_q_law
    from stochvolmodels.models.basket.model import CorrelatedLocalVolModel
    from stochvolmodels.models.basket.simulation import monitoring_grid
    from stochvolmodels.models.lsv.local_vol import LocalVolSurface
    from stochvolmodels.models.lsv.simulation import LSVMonteCarloConfig
    from stochvolmodels.pde_solvers import Grid1D

    def mean_se(x, antithetic=False):
        x = np.asarray(x, dtype=float)
        if antithetic:
            h = x.size // 2
            x = 0.5 * (x[:h] + x[h:2 * h])
        return x.mean(), x.std(ddof=1) / np.sqrt(x.size)

    p = TgarchParams(theta=0.2, kappa1=4.0, kappa2=4.0, beta=-1.0, eps=1.0, sigma0=0.2, r=0.03,
                     gamma0=0.4, gamma1=0.5, eta0=0.3, eta1=-0.8, spot0=100.0)
    lim = derive_tgarch_limit_params(p)
    put("tgarch_limit", [lim.kappa1_hat, lim.kappa2_hat, lim.theta_hat, lim.d0, lim.d1_hat, lim.lambda0_bar,
                         lim.lambda1_bar, lim.vartheta, lim.drift(0.15)])
    put("tgarch_grid", list(_step_grid(1.0, 1.0 / 252.0)) + list(_step_grid(0.5, 0.1)) + list(_step_grid(0.3, 0.1)))
    m, v = _exact_q_law(np.array([0.1, 0.2, 0.4]), 1.0 / 252.0, p)
    put("tgarch_qlaw", np.r_[m, v])
    model = TgarchModel(p)
    vals = []
    for measure in ("P", "Q_EXACT", "Q_LIMIT"):
        paths = model.simulate_paths(measure=measure, maturity=0.5, max_dt=1.0 / 252.0, n_paths=40000, seed=3)
        spot = paths.assets[:, 1, 0]
        sigma = paths.states["sigma"][:, 1]
        for x in (spot, sigma):
            vals.extend(mean_se(x, antithetic=True))
    paths = model.simulate_paths(measure="P", maturity=0.5, max_dt=1.0 / 252.0, n_paths=40000, seed=5,
                                 track_log_weights=True)
    w = np.exp(paths.log_likelihood_ratios)
    vals.extend(mean_se(w * paths.assets[:, 1, 0], antithetic=True))
    put("tgarch_mc", vals)

    axis = Grid1D.uniform(-1.0, 1.0, 5)
    sa = LocalVolSurface(np.array([0.5, 1.0]), axis, np.array([[0.30, 0.25, 0.20, 0.18, 0.17], [0.28, 0.24, 0.2, 0.19, 0.18]]))
    sb = LocalVolSurface(np.array([1.0]), axis, np.array([[0.35, 0.3, 0.25, 0.24, 0.24]]))
    bm = CorrelatedLocalVolModel(asof="t0", asset_ids=("A", "B"), currencies=("USD", "EUR"), settlement_currency="USD",
                                 surfaces=(sa, sb), curve_times=[0.0, 0.4, 1.0],
                                 forward_levels=[[100.0, 50.0], [101.0, 50.2], [103.0, 50.5]],
                                 correlation=[[1.0, 0.6], [0.6, 1.0]], fx_vols=[0.0, 0.1],
                                 equity_fx_correlations=[0.0, 0.5])
    put("basket_grid", monitoring_grid(bm, np.array([0.25, 0.75, 1.0]), steps_per_year=12))
    put("basket_grid_plain", monitoring_grid(bm, np.array([0.3, 1.0])))
    put("basket_logfwd", bm.log_forwards(np.array([0.0, 0.2, 0.4, 0.7, 1.0])).ravel())
    prov = bm.marginal_pde_coefficient_provider("B")
    c = prov.evaluate(0.5, Grid1D.uniform(-1.0, 1.0, 9))
    put("basket_quanto", np.r_[c.variance, c.drift])
    cfg = LSVMonteCarloConfig(paths=40000, seed=41)
    paths = bm.simulate_paths(observation_times=np.array([0.0, 0.5, 1.0]), config=cfg)
    idx = [list(paths.observation_times).index(t) for t in (0.5, 1.0)]
    vals = []
    for k in idx:
        for j in range(2):
            vals.extend(mean_se(paths.assets[:, k, j], antithetic=True))
            vals.extend(mean_se(paths.states["quadratic_variance"][:, k, j], antithetic=True))
    la = np.log(paths.assets[:, idx[-1], 0]); lb = np.log(paths.assets[:, idx[-1], 1])
    vals.append(np.corrcoef(la, lb)[0, 1])
    put("basket_mc", vals)
    put("basket_times", paths.observation_times)


def basket_market():
    from stochvolmodels.models.basket.model import CorrelatedLocalVolModel
    from stochvolmodels.models.lsv.local_vol import LocalVolSurface
    from stochvolmodels.pde_solvers import Grid1D
    axis = Grid1D.uniform(-1.0, 1.0, 5)
    sa = LocalVolSurface(np.array([0.5, 1.0]), axis, np.array([[0.30, 0.25, 0.20, 0.18, 0.17], [0.28, 0.24, 0.2, 0.19, 0.18]]))
    sb = LocalVolSurface(np.array([1.0]), axis, np.array([[0.35, 0.3, 0.25, 0.24, 0.24]]))
    return CorrelatedLocalVolModel(asof="t0", asset_ids=("A", "B"), currencies=("USD", "EUR"), settlement_currency="USD",
                                   surfaces=(sa, sb), curve_times=[0.0, 0.4, 1.0],
                                   forward_levels=[[100.0, 50.0], [101.0, 50.2], [103.0, 50.5]],
                                   correlation=[[1.0, 0.6], [0.6, 1.0]], fx_vols=[0.0, 0.1],
                                   equity_fx_correlations=[0.0, 0.5])


def section_products():
    from stochvolmodels.products.payoffs import _vanilla_payoff
    from stochvolmodels.utils.config import OptionType
    from stochvolmodels.products.accumulator import AccumulatorTerms, AccumulatorState, AccumulatorDirection
    from stochvolmodels.pricers.accumulator import (
        quote_accumulator_strike, value_accumulator, AccumulatorPdeConfig)
    from stochvolmodels.products.barrier_reverse_convertible import BrcTerms, BrcState, Monitoring, TouchState
    from stochvolmodels.pricers.barrier_reverse_convertible import value_brc, quote_brc_coupon, BrcConfig
    from stochvolmodels.pricers._barrier_monitoring import barrier_hit_weights
    from stochvolmodels.models.lsv.simulation import LSVMonteCarloConfig

    u = np.array([80.0, 95.0, 100.0, 110.0])
    put("prod_vanilla", np.r_[_vanilla_payoff(u, strike=100.0, option_type=OptionType.CALL),
                              _vanilla_payoff(u, strike=100.0, option_type=OptionType.PUT)])
    model = basket_market()
    fix = np.arange(1, 14) / 52.0
    pay = np.array([4, 8, 13]) / 52.0
    idx = np.array([0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 2])
    terms = AccumulatorTerms(asset_id="A", direction=AccumulatorDirection.ACCUMULATOR, original_spot=100.0,
                             barrier=106.0, notional=1.0e6, currency="USD", fixing_times=fix, payment_times=pay,
                             payment_indices=idx)
    dec = AccumulatorTerms(asset_id="A", direction=AccumulatorDirection.DECUMULATOR, original_spot=100.0,
                           barrier=94.0, notional=1.0e6, currency="USD", fixing_times=fix, payment_times=pay,
                           payment_indices=idx)
    put("acc_cash", np.r_[terms.fixing_cash(np.array([90.0, 99.0, 101.0]), 0.97),
                          dec.fixing_cash(np.array([90.0, 99.0, 101.0]), 1.03)])
    st = AccumulatorState.at_issue(terms, "t0")
    st1, paid1 = st.advance(terms, asof="t1", elapsed=5.0 / 52.0, closes=np.array([99.0, 101.0, np.nan, 98.0, 102.0]),
                            strike_ratio=0.97)
    st2, paid2 = AccumulatorState.at_issue(terms, "t0").advance(
        terms, asof="t2", elapsed=6.0 / 52.0, closes=np.array([99.0, 101.0, 97.0, 98.0, 107.0, 99.0]), strike_ratio=0.97)
    put("acc_state", np.r_[st1.fixed_unpaid, paid1, float(st1.stopped), float(st1.history_complete),
                           st2.fixed_unpaid, paid2, float(st2.stopped), st2.outstanding_payments(terms)])
    cfg = AccumulatorPdeConfig(nodes=401, half_width=1.0, substeps=2, max_refinements=2, pv_tolerance_bp=50.0,
                               strike_tolerance_bp=50.0)
    dfs = np.exp(-0.03 * pay)
    q = quote_accumulator_strike(terms, model, discount_factors=dfs, discount_currency="USD", config=cfg)
    d = q.diagnostics
    put("acc_quote", [q.strike_ratio, q.par_residual, d.nodes, d.half_width, d.substeps, d.refinements,
                      d.peak_negative_mass, d.peak_mass_error, d.pv_change_bp, d.strike_change_bp] + list(d.survival))
    qd = quote_accumulator_strike(dec, model, discount_factors=dfs, discount_currency="USD", config=cfg)
    put("acc_quote_dec", [qd.strike_ratio, qd.par_residual] + list(qd.diagnostics.survival))
    live = AccumulatorState(asof="t0", elapsed=2.0 / 52.0, fixed_unpaid=np.array([1500.0, 0.0, 0.0]))
    v = value_accumulator(terms, live, model, strike_ratio=0.97, discount_factors=dfs, discount_currency="USD",
                          config=cfg)
    put("acc_value", [v.value, v.future_fixings_pv, v.fixed_unpaid_pv, v.diagnostics.refinements] +
        list(v.diagnostics.survival))

    a = np.arange(60, dtype=float).reshape(6, 5, 2)
    lv = 100.0 * np.exp(np.cumsum(0.02 * np.sin(1.7 * a + 0.3), axis=1))
    cv = np.cumsum(np.full((6, 5, 2), 0.0004), axis=1) - 0.0004
    eligible = np.ones((4, 2), dtype=bool)
    eligible[1, 0] = False
    put("prod_bridge", barrier_hit_weights(lv, cv, np.array([0, 1]), np.array([97.0, 96.5]), eligible).ravel())

    bt = BrcTerms(asset_ids=("A", "B"), fixings=np.array([100.0, 50.0]), barriers=np.array([70.0, 35.0]),
                  fixing_time=1.0, payment_time=1.0, currency="USD")
    paid = value_brc(bt, BrcState(asof="t0", touch=TouchState.CLEAR, paid=False), model, coupon=0.05,
                     discount_factor=0.97, discount_currency="USD",
                     config=BrcConfig(mc=LSVMonteCarloConfig(paths=20000, seed=3, steps_per_year=252),
                                      groups_per_block=2500, max_refinement=0))
    put("brc_mc", [paid.value, paid.standard_error, paid.expected_loss, paid.loss_error])
    put("brc_mc_bounds", [paid.hit_probability, paid.loss_bounds[0], paid.loss_bounds[1]])
    past = BrcTerms(asset_ids=("A", "B"), fixings=np.array([100.0, 50.0]), barriers=np.array([70.0, 35.0]),
                    fixing_time=-0.1, payment_time=0.2, currency="USD")
    fx = value_brc(past, BrcState(asof="t0", touch=TouchState.HIT, final_levels=np.array([80.0, 45.0])), model,
                   coupon=0.05, discount_factor=0.99, discount_currency="USD")
    put("brc_fixed", [fx.value, fx.redemption_pv, fx.coupon_pv, fx.expected_loss, fx.hit_probability])


def section_solvers():
    from stochvolmodels.models.logsv.affine_expansion import compute_logsv_a_mgf_grid
    import stochvolmodels.utils.mgf_pricer as mgfp
    phi = mgfp.get_phi_grid(is_spot_measure=True, max_phi=41, vol_scaler=0.1)
    z = np.zeros_like(phi)
    for name in ("base", "btc"):
        p = LOGSV_SETS[name]
        for tag, kw in (("bdf", dict(is_stiff_solver=True)), ("analytic", dict(is_analytic=True))):
            if tag == "analytic" and name == "btc":
                continue  # the 10 fixed-point iterations diverge for these parameters, in Python too
            for order in (ExpansionOrder.FIRST, ExpansionOrder.SECOND):
                a1, lm = compute_logsv_a_mgf_grid(0.7, phi, z, z, p.sigma0, p.theta, p.kappa1, p.kappa2, p.beta,
                                                  p.volvol, expansion_order=order, **kw)
                put(f"solver_{tag}_{name}_{order.name.lower()}", np.r_[lm.real, lm.imag])
        pricer = LogSVPricer()
        put(f"solver_chain_bdf_{name}", flat(pricer.price_chain(uniform_chain(), p, is_stiff_solver=True)))
        if name != "btc":
            put(f"solver_chain_analytic_{name}", flat(pricer.price_chain(uniform_chain(), p, is_analytic=True)))


def section_fitters():
    import time
    from stochvolmodels.pde_solvers import Grid1D, TensorGrid2D
    from stochvolmodels.models.lsv.local_vol import LocalVolSurface, LocalVolFamily
    from stochvolmodels.fitters.lsv_projection import (
        SequentialLSVProjector, LSVProjectionConfig, project_conditional_variance, recover_leverage_slice)
    from stochvolmodels.fitters.lsv_fixed_point import LSVFixedPointCalibrator, LSVFixedPointConfig
    from stochvolmodels.fitters.dupire import CallSurface, DupireRecoverer, DupireRepairPolicy
    from stochvolmodels.fitters.lsv_parametric import (
        LSVParametricCalibrator, LSVParametricCalibrationConfig, ImpliedVolCalibrationTarget, calibration_weights,
        CalibrationWeighting)
    from stochvolmodels.fitters.lsv_market import LSVOptionChainAdapter
    from stochvolmodels.fitters.lsv_market_pipeline import LSVMarketPipeline
    from stochvolmodels.fitters.sparse_local_vol import fit_sparse_local_vol
    from stochvolmodels.pricers.logsv_pde_pricer import LogSvPdePricer
    from stochvolmodels.pricers.lsv_mc_pricer import LSVMonteCarloPricer
    from stochvolmodels.models.lsv.simulation import LSVMonteCarloConfig
    from stochvolmodels.models.lsv import FixedLogForwardJump
    import vanilla_option_pricers as vop

    # conditional moments and leverage recovery on a synthetic density
    x = Grid1D.concentrated(-0.9, 0.9, 41, 0.0, 0.12)
    y = Grid1D([0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.5])
    g = TensorGrid2D(x, y)
    dens = np.exp(-0.5 * (x.nodes[:, None] / 0.2) ** 2 - 0.5 * ((y.nodes[None, :] - 0.2) / 0.07) ** 2)
    dens[-3:, :] *= 1e-20
    dens /= g.integrate(dens)
    cfg = LSVProjectionConfig(damping=0.7)
    mom = project_conditional_variance(g, dens, cfg)
    put("fit_moments", np.r_[mom.marginal, mom.conditional_second_moment[~mom.invalid_moment_mask],
                             mom.invalid_moment_mask.astype(float)])
    target = 0.22 + 0.05 * np.tanh(-x.nodes)
    upd = recover_leverage_slice(target, mom, np.full(x.size, 1.1), cfg, volatility_scale=1.05)
    put("fit_leverage", np.r_[upd.effective_second_moment, upd.bounded_leverage, upd.accepted_leverage,
                              upd.capped_mask.astype(float)])

    # projector and fixed point on the documented grid with a skewed target
    xg = Grid1D.concentrated(-0.9, 0.9, 81, 0.0, 0.12)
    grid = TensorGrid2D(xg, Grid1D.concentrated(0.0, 0.8, 41, 0.2, 0.05))
    params = LogSvParams(sigma0=0.2, theta=0.2, beta=-0.3, volvol=0.4, kappa1=2.0, kappa2=2.0)
    local = LocalVolSurface([0.1, 0.2], xg, np.vstack([0.24 - 0.05 * np.tanh(2 * xg.nodes),
                                                       0.25 - 0.04 * np.tanh(2 * xg.nodes)]))
    t0 = time.time()
    proj = SequentialLSVProjector(grid).project(params, local, steps_per_interval=16)
    put("fit_projector", np.r_[proj.model.leverage_surface.values.ravel(),
                               flat([r.model_prices for r in proj.repricing]),
                               flat([r.target_prices for r in proj.repricing])])
    mid = SequentialLSVProjector(grid, LSVProjectionConfig(collocation="midpoint")).project(
        params, local, steps_per_interval=16)
    put("fit_projector_mid", mid.model.leverage_surface.values.ravel())
    fpc = LSVFixedPointCalibrator(grid, LSVFixedPointConfig(maximum_iterations=30))
    fp = fpc.calibrate(params, local, steps_per_interval=16)
    put("fit_fixed_point", np.r_[fp.model.leverage_surface.values.ravel(),
                                 [len(s.iterations) for s in fp.slices]])
    print("projection time", time.time() - t0)

    # Dupire recovery: Black flat strip (exact buckets) and a skewed surface with repair
    times = np.array([0.1, 0.2, 0.35, 0.5])
    strikes = np.array([70.0, 80.0, 90.0, 95.0, 100.0, 105.0, 110.0, 120.0, 135.0])
    fwds = np.array([100.0, 100.5, 101.0, 101.5])
    dfs = np.array([0.995, 0.99, 0.982, 0.975])
    fk = np.array([85.0, 90.0, 95.0, 100.0, 105.0, 110.0, 115.0])
    flat_calls = np.vstack([vop.compute_bsm_vanilla_slice_prices(ttm=t, forward=100.0, strikes=fk,
                                                                 vols=np.full(fk.size, 0.22),
                                                                 optiontypes=np.full(fk.size, "C"), discfactor=1.0)
                            for t in times])
    cs = CallSurface(times, fk, flat_calls, 100.0, 1.0)
    res = DupireRecoverer().continuous(cs, repair_policy=DupireRepairPolicy(1e-8, 9.0))
    put("dupire_flat", np.r_[res.raw_local_variance.ravel(), res.valid_mask.ravel().astype(float)])
    put("dupire_flat_buckets", res.to_local_vol_surface().values.ravel())
    skew_vols = [0.24 - 0.08 * np.log(strikes / f) for f in fwds]
    skew_calls = np.vstack([vop.compute_bsm_vanilla_slice_prices(ttm=t, forward=f, strikes=strikes, vols=v,
                                                                 optiontypes=np.full(strikes.size, "C"), discfactor=d)
                            for t, f, d, v in zip(times, fwds, dfs, skew_vols)])
    cs2 = CallSurface(times, strikes, skew_calls, fwds, dfs)
    res2 = DupireRecoverer().continuous(cs2, repair_policy=DupireRepairPolicy(0.01, 0.2))
    put("dupire_skew", np.r_[res2.local_variance.ravel(), res2.repaired_mask.ravel().astype(float)])
    put("dupire_skew_buckets", res2.to_local_vol_surface().values.ravel())
    put("dupire_skew_hist", res2.to_local_vol_surface(historical_endpoints=True).values.ravel())
    res3 = DupireRecoverer().jump_adjusted(cs2, FixedLogForwardJump(0.3, -0.1),
                                           repair_policy=DupireRepairPolicy(0.01, 0.2))
    put("dupire_jump", np.r_[res3.jump_adjustment.values.ravel(), res3.local_variance.ravel()])
    put("dupire_jump_buckets", res3.to_local_vol_surface().values.ravel())

    # parametric calibration (flat family, test case) and a product-family fit
    xp = Grid1D.concentrated(-0.9, 0.9, 101, 0.0, 0.12)
    gp = TensorGrid2D(xp, Grid1D([0.1, 0.15, 0.2, 0.25, 0.3]))
    pp = LogSvParams(sigma0=0.2, theta=0.2, beta=0.0, volvol=0.0)
    vols = np.array([0.2, np.sqrt((0.2**2 + 0.26**2) / 2)])
    tgt = ImpliedVolCalibrationTarget([0.1, 0.2], [94.0, 100.0, 106.0], np.repeat(vols[:, None], 3, axis=1), 100.0, 0.97)
    put("fit_target_calls", tgt.target_calls.ravel())
    put("fit_weights", np.r_[calibration_weights(CalibrationWeighting.VEGA_NORMALIZED, 0.2, 100.0, tgt.strikes, [0.2, 0.21, 0.23]),
                             calibration_weights(CalibrationWeighting.LEGACY_ATM, 0.2, 100.0, tgt.strikes, [0.2, 0.21, 0.23])])
    loc = LocalVolSurface(tgt.times, xp, np.repeat([[0.2], [0.26]], xp.size, axis=1))
    t0 = time.time()
    fit = LSVParametricCalibrator(gp, LSVParametricCalibrationConfig(family=LocalVolFamily.FLAT)).calibrate(
        pp, tgt, loc, [40, 60], initial_parameters=[[0.8], [0.9]])
    put("fit_parametric_flat", np.r_[fit.parameter_values.ravel(),
                                     flat([r.final_evaluation.model_implied_volatilities for r in fit.slices])])
    tgt2 = ImpliedVolCalibrationTarget([0.15], np.linspace(0.88, 1.12, 7), [[0.25, 0.235, 0.222, 0.21, 0.202, 0.197, 0.195]])
    loc2 = LocalVolSurface(tgt2.times, Grid1D(np.log(tgt2.strikes)), [[0.25, 0.235, 0.222, 0.21, 0.202, 0.197, 0.195]])
    fit2 = LSVParametricCalibrator(gp, LSVParametricCalibrationConfig(family=LocalVolFamily.SKEW)).calibrate(
        pp, tgt2, loc2, [40])
    put("fit_parametric_skew", np.r_[fit2.slices[0].prefit_parameters, fit2.parameter_values.ravel(),
                                     fit2.slices[0].final_evaluation.model_implied_volatilities])
    print("parametric time", time.time() - t0)

    # market adapter and pipeline (deterministic parts)
    f, d = np.array([79.0, 104.0, 131.0]), np.array([0.99, 0.96, 0.92])
    moneyness = ([1.15, 0.87, 1.0, 0.95, 1.05], [0.85, 1.10, 0.97, 1.03], [1.13, 1.0, 0.94, 0.89, 1.06, 1.18])
    chain = OptionChain(ttms=np.array([0.1, 0.2, 0.35]), forwards=f, discfactors=d, ids=np.array(["front", "next", "last"]),
                        strikes_ttms=tuple(v * np.array(k) for v, k in zip(f, moneyness)),
                        optiontypes_ttms=tuple(np.where(np.array(k) < 1, "P", "C") for k in moneyness),
                        bid_ivs=tuple(np.full(len(k), 0.17) for k in moneyness),
                        ask_ivs=tuple(np.full(len(k), 0.23) for k in moneyness))
    inp = LSVOptionChainAdapter(chain).build_calibration_input(grid_size=7)
    put("fit_market", np.r_[inp.log_moneyness, inp.target.implied_volatilities.ravel(), inp.target.target_calls.ravel()])
    y5 = Grid1D([0.10, 0.15, 0.20, 0.25, 0.30])
    pipeline = LSVMarketPipeline(
        LSVParametricCalibrator(TensorGrid2D(Grid1D.concentrated(-1.0, 1.0, 101, 0.0, 0.12), y5),
                                LSVParametricCalibrationConfig(family=LocalVolFamily.FLAT)),
        LogSvPdePricer(grid=TensorGrid2D(Grid1D.concentrated(-1.1, 1.1, 151, 0.0, 0.12), y5), steps_per_interval=(24, 36, 48)),
        LSVMonteCarloPricer(config=LSVMonteCarloConfig(16384, 144, 71)))
    t0 = time.time()
    run = pipeline.run(chain, pp, grid_size=7, repair_policy=DupireRepairPolicy(0.03, 0.038),
                       calibration_steps_per_interval=[18, 24, 32])
    put("fit_pipeline", np.r_[run.prefit_local_volatility.values.ravel(), run.calibration.parameter_values.ravel(),
                              flat([r.pde_prices for r in run.original]), flat([r.pde_implied_vols for r in run.normalized]),
                              run.acceptance.dupire_repaired_fraction, run.acceptance.pde_target_iv_rmse,
                              run.acceptance.market_spread_coverage])
    put("fit_pipeline_mc", np.r_[flat([r.mc_prices for r in run.original]),
                                 flat([r.mc_standard_errors for r in run.original])])
    print("pipeline time", time.time() - t0)

    # sparse local volatility
    sl_chain = OptionChain(ttms=np.array([180 / 365]), forwards=np.ones(1), discfactors=np.array([0.98]), ids=np.array(["6M"]),
                           strikes_ttms=[np.array([0.8, 0.9, 1.0, 1.1, 1.2])],
                           optiontypes_ttms=[np.array(["P", "P", "C", "C", "C"])],
                           mid_ivs=[np.array([0.25, 0.235, 0.22, 0.212, 0.204])])
    sl = fit_sparse_local_vol(sl_chain, spot=1.0)
    put("fit_sparse", np.r_[sl.surface.values.ravel(), sl.residual_iv_bp, sl.refined_iv_bp, sl.time_grid[-2:]])


def section_rough():
    import time
    from scipy.special import roots_legendre
    from stochvolmodels.models.rough_logsv.params import RoughLogSvParams, RoughKernel
    from stochvolmodels.models.rough_logsv import _classical_pde as cp
    from stochvolmodels.models.rough_logsv.history import (
        prepare_history, simulate_history, conditional_payoffs, raw_forward, exact_linear_discrete_moments)
    from stochvolmodels.models.rough_logsv.multilevel import (
        brownian_bridge, summarize_replicates, RoughMCConfig, DiscretePdeControl)
    from stochvolmodels.models.rough_logsv.rough_kernel import (error_l2, error_l2_optimal_weights, european_rule)
    from stochvolmodels.models.rough_logsv.kernel_fit import (
        fractional_moment_targets, markov_moment_targets, kernel_mass_errors, max_time_step, max_weight_sum, MomentKey)
    from stochvolmodels.models.rough_logsv.split_simulation import (
        simulate_split_step, log_spot_full_combined, drift_ode_solve3)
    from stochvolmodels.pricers.rough_logsv_pricer import RoughLogSVPricer, ClassicalPdeConfig
    from stochvolmodels.pricers.logsv_pricer import (
        rough_logsv_mc_chain_pricer_split_step, rough_logsv_mc_chain_pricer_fixed_randoms)

    for n in (9, 64):
        x, w = roots_legendre(n)
        put(f"rough_legendre_{n}", np.r_[x, w])
    prm = RoughLogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=2.5, beta=0.2, epsilon=0.9, H=0.5)
    model = cp.from_row(prm)
    z = 0.5 - 1j * np.array([0.0, 0.7, 3.0, 11.0])
    for form in ("direct", "gauge"):
        tr = cp.transforms(model, z, np.array([7, 30]), subdivisions=20, halfwidth=3, per_day=4, formulation=form)
        put(f"rough_transforms_{form}", np.r_[tr.real.ravel(), tr.imag.ravel()])
    chain = OptionChain(ttms=np.array([7, 30]) / 365, forwards=np.array([100.0, 101.0]), discfactors=np.array([0.999, 0.995]),
                        strikes_ttms=(np.array([95.0, 100.0, 105.0]), np.array([90.0, 101.0, 112.0])),
                        optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])), ids=np.array(["1w", "1m"]))
    pde = RoughLogSVPricer(pde_config=ClassicalPdeConfig(subdivisions=20, halfwidth=3.0, steps_per_day=4, degree=64,
                                                         cutoff=64.0))
    put("rough_pde_prices", flat(pde.price_chain(chain, prm)))
    cvol = RoughLogSvParams(sigma0=0.3, theta=0.3, kappa1=0.0, kappa2=0.0, beta=0.0, epsilon=0.0, H=0.3)
    put("rough_const_prices", flat(RoughLogSVPricer().price_chain(chain, cvol)))

    rp = RoughLogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=2.5, beta=0.2, epsilon=0.9, H=0.3)
    kern = RoughKernel((0.5, 8.0, 120.0), (0.6, 0.5, 0.4), 0.3)
    prep = prepare_history(rp, kern, 1 / (365 * 8))
    put("rough_prep", np.r_[np.abs(prep["r"]), prep["lam"], np.abs(prep["qstar"]), prep["sigma_bar"], prep["decay"],
                            np.sort(np.abs(np.linalg.eigvalsh(prep["reward"])))])
    rs = np.random.RandomState(5)
    normal = rs.standard_normal((8 * 30, 6))
    out, low = simulate_history(prep, normal, np.array([8 * 7, 8 * 30]))
    put("rough_history", np.r_[out[:3].ravel(), low])
    pays = conditional_payoffs(out[0], out[1], rp.rho, np.array([0.9, 1.0, 1.1])[:, None, None],
                               np.array([False, True, True])[:, None, None])
    put("rough_payoffs", np.r_[pays.ravel(), raw_forward(out[0], out[1], rp.rho).ravel()])
    lin = RoughLogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=0.0, beta=0.2, epsilon=0.9, H=0.3)
    prep0 = prepare_history(lin, kern, 1 / (365 * 8), tilt=0.0)
    put("rough_moments", exact_linear_discrete_moments(prep0, np.array([8, 56, 240])).ravel())
    zb = np.random.RandomState(9).standard_normal((3, 16))
    put("rough_bridge", brownian_bridge(zb).ravel())
    lv = np.random.RandomState(3).standard_normal((2, 4, 3)) * 0.01
    sm = np.random.RandomState(4).standard_normal((4, 3)) * 0.001
    fw = 1 + np.random.RandomState(6).standard_normal((4, 2)) * 0.0005
    summ = summarize_replicates(lv, sm, fw, np.array([0.0001, 0.0, 0.0002]))
    put("rough_summary", np.r_[summ["price"], summ["standard_error"], summ["price_halfwidth"], summ["time_halfwidth"],
                               summ["smoothing_halfwidth"], summ["raw_forward"], summ["raw_forward_halfwidth"]])

    # multilevel prices (statistical): classical-PDE control means with zero validation error
    days = np.array([7, 30])
    strikes = np.array([0.95, 1.0, 1.05, 0.9, 1.0, 1.1])
    calls = np.array([False, True, True, False, True, True])
    expiry = np.array([0, 0, 0, 1, 1, 1])
    cparams = RoughLogSvParams(sigma0=0.4, theta=0.35, kappa1=2.0, kappa2=2.5, beta=0.2, epsilon=0.9, H=0.5)
    u, w = cp.contour(64, 64.0)
    trc = cp.transforms(cp.from_row(cparams), 0.5 - 1j * u, days, subdivisions=20, halfwidth=3, per_day=4)
    means = np.array([cp.calls(u, w, trc[e], [k])[0] - (0 if c else 1 - k) for e, k, c in zip(expiry, strikes, calls)])
    control = DiscretePdeControl(cparams, tuple(days), tuple(expiry), tuple(strikes), tuple(calls), tuple(means),
                                 tuple([0.002] * 6), tuple((0.0, 0.0) for _ in range(6)), steps_per_day=16)
    cfg = RoughMCConfig(grids=(32, 64), pairs=(64, 32), replicates=4, raw_pairs=32, chunk_pairs=32)
    comparison = RoughKernel((0.6, 9.0, 110.0), (0.6, 0.5, 0.4), 0.3)
    mc_chain = OptionChain(ttms=days / 365, forwards=np.array([1.0, 1.0]), discfactors=np.array([1.0, 1.0]),
                           strikes_ttms=(strikes[:3], strikes[3:]),
                           optiontypes_ttms=(np.where(calls[:3], "C", "P"), np.where(calls[3:], "C", "P")),
                           ids=np.array(["1w", "1m"]))
    t0 = time.time()
    res = RoughLogSVPricer(kern, comparison, cfg, control).price_chain_result(mc_chain, rp)
    print("multilevel time", time.time() - t0)
    put("rough_control_means", means)
    put("rough_multilevel", np.r_[res.normalized_summary["price"], res.normalized_summary["price_halfwidth"]])

    # kernel tools
    nodes = np.array([0.7, 9.0, 140.0])
    weights = np.array([0.5, 0.45, 0.6])
    err, grad = error_l2(0.2, nodes, weights, 1.0, output="gradient")
    put("rough_error_l2", np.r_[err, grad])
    e1, g1, w1 = error_l2_optimal_weights(0.2, 1.0, nodes.copy(), output="gradient")
    put("rough_error_opt", np.r_[e1, g1, w1])
    e1, g1, w1 = error_l2_optimal_weights(0.2, 1.0, np.array([2.0]), output="gradient")
    put("rough_error_opt1", np.r_[e1, g1, w1])
    for h, n in ((0.1, 2), (0.3, 3)):
        xe, we = european_rule(h, n, 1.0)
        put(f"rough_european_{h}_{n}", np.r_[xe, we])
    tg = fractional_moment_targets(0.2, 0.5, 0.5, 2.0, 0.5, maturities=(0.25, 1.0), n_grid=200)
    put("rough_fractional_targets", np.r_[[tg[k] for k in MomentKey]].ravel())
    mt = markov_moment_targets(nodes, weights, 0.5, 0.5, 2.0, 0.5, maturities=(0.25, 1.0))
    put("rough_markov_targets", np.r_[[mt[k] for k in MomentKey]].ravel())
    put("rough_mass_errors", list(kernel_mass_errors(nodes, weights, 0.2, 1.0)) +
        [max_time_step(1.5, 0.8), max_weight_sum(0.8, 1 / 365)])

    # split-step simulation
    sp_nodes = np.array([0.5, 8.0, 120.0]); sp_w = np.array([0.6, 0.5, 0.4])
    npath = 8
    grid = np.linspace(0.0, 0.1, 37)
    rz = np.random.RandomState(12)
    z0 = rz.standard_normal((36, npath)); z1 = rz.standard_normal((36, npath))
    v0 = np.full(3, 0.4 / sp_w.sum())
    vec = lambda a: np.repeat(a[:, None], npath, axis=1)
    vt = np.hypot(0.2, 0.9); rho = 0.2 / vt
    paths = simulate_split_step(vec(sp_nodes), vec(sp_w), vec(v0), 0.35, 2.0, 2.5, 0.0, vec(v0), rho, vt, grid, npath, z0, z1)
    put("rough_split", np.r_[paths.log_spot, paths.qvar, paths.jump, paths.factors.ravel(), paths.n_fallback, paths.n_floor])
    ls, vol, qv = log_spot_full_combined(vec(sp_nodes), vec(sp_w), vec(v0), 0.35, 2.0, 2.5, 0.0, vec(v0), rho, vt, grid,
                                         npath, z0, z1)
    put("rough_combined", np.r_[ls.ravel(), qv.ravel(), vol.ravel()])
    put("rough_drift3", drift_ode_solve3(vec(sp_nodes), vec(v0), 0.35, 2.0, 2.5, vec(v0) * 1.1, vec(sp_w), 0.01).ravel())
    rchain = OptionChain(ttms=np.array([0.05, 0.1]), forwards=np.array([100.0, 100.0]), discfactors=np.array([1.0, 0.999]),
                         strikes_ttms=(np.array([95.0, 100.0, 105.0]), np.array([90.0, 100.0, 110.0])),
                         optiontypes_ttms=(np.array(["P", "C", "C"]), np.array(["P", "C", "C"])), ids=np.array(["a", "b"]))
    zz0 = np.random.RandomState(21).standard_normal((36, 400)); zz1 = np.random.RandomState(22).standard_normal((36, 400))
    grids = [np.linspace(0.0, 0.05, 19), np.linspace(0.0, 0.1, 37)]
    pr, se = rough_logsv_mc_chain_pricer_split_step(rchain.ttms, rchain.forwards, rchain.discfactors, rchain.strikes_ttms,
                                                     rchain.optiontypes_ttms, zz0, zz1, 0.4, 0.35, 2.0, 2.5, 0.2, 0.9,
                                                     sp_w, sp_nodes, grids)
    put("rough_split_chain", np.r_[flat(pr), flat(se)])
    pr, se = rough_logsv_mc_chain_pricer_fixed_randoms(rchain.ttms, rchain.forwards, rchain.discfactors, rchain.strikes_ttms,
                                                       rchain.optiontypes_ttms, zz0, zz1, 0.4, 0.35, 2.0, 2.5, 0.2, 0.9,
                                                       sp_w, sp_nodes, grids)
    put("rough_fixed_chain", np.r_[flat(pr), flat(se)])


def section_rates():
    import vanilla_option_pricers as vop
    from stochvolmodels.utils import rate_core as rc
    from stochvolmodels.pricers.factor_hjm import rate_evaluate as rev
    from stochvolmodels.pricers.factor_hjm import rate_logsv_ivols as riv
    from stochvolmodels.pricers.factor_hjm.rate_factor_basis import Cheyette1D, NelsonSiegel, CheyettePEND
    from stochvolmodels.pricers.factor_hjm.rate_logsv_params import (MultiFactRateLogSvParams, RateLogSvParams,
                                                                     TermStructure)
    from stochvolmodels.pricers.factor_hjm import rate_logsv_pricer as rlp
    from stochvolmodels.pricers.factor_hjm.rate_affine_expansion import (UnderlyingType, compute_logsv_a_mgf_grid,
                                                                         func_a_ode_quadratic_terms)
    from stochvolmodels.pricers.factor_hjm.factor_hjm_pricer import calc_mc_vols
    from stochvolmodels.models.logsv.affine_expansion import ExpansionOrder

    # rate_core and rate_evaluate
    ts = np.array([0.0, 1.0, 2.0, 5.0])
    put("rates_bracket", [rc.bracket(ts, t) for t in (0.0, 0.5, 2.0, 4.0, 6.0)])
    put("rates_pw_const", [rc.pw_const(ts, np.array([0.1, 0.2, 0.3]), t, False, 1) for t in (0.0, 0.5, 2.0, 4.0, 6.0)] +
        [rc.pw_const(ts, np.array([0.1, 0.2, 0.3, 0.4]), t, True, 0) for t in (0.0, 1.5, 6.0)])
    put("rates_swap_schedule", np.r_[rc.get_default_swap_term_structure(2.0, 5.0),
                                     rc.get_default_swap_term_structure(0.25, 2.5)])
    put("rates_df_fast", [rc.df_fast(t, c) for c in ("USD", "JPY", "USD_NS") for t in (0.0, 0.5, 3.0, 10.0)])
    put("rates_ttms_grid", rc.generate_ttms_grid(np.array([0.5, 2.0])))
    put("rates_curve", [rc.swap_rate("USD", 0.5, np.array([1.0, 2.0, 3.0, 4.0])), rc.libor_rate("JPY", 1.0, 0.25),
                        rc.G(0.1, 0.5, 3.0)])
    sched = np.array([1.0, 2.0, 3.0, 4.0, 6.0])
    put("rates_hw", [rev.bond(0.5, 3.0, 0.01, 0.002, m, False) for m in range(5)] +
        [rev.annuity(0.5, sched, 0.01, 0.002, m) for m in range(3)] + list(rev.swap_rate(0.5, sched, 0.01, 0.002)) +
        [rev.libor_rate(0.5, 1.0, 1.25, 0.01, 0.002)])

    # normal implied vols and the SABR-type expansion
    cases = [(0.04, 1.0, 0.04, 0.006, "C"), (0.04, 1.0, 0.03, 0.0125, "C"), (0.04, 0.5, 0.05, 0.0021, "C"),
             (0.04, 2.0, 0.05, 0.0155, "P"), (0.04, 2.0, 0.03, 0.0035, "P"), (0.04, 1.0, 0.07, 1e-12, "C"),
             (0.04, 1.0, 0.02, 0.005, "C")]
    # a price below intrinsic value has no implied vol (NaN, written as -1)
    put("rates_normal_ivols", np.nan_to_num([vop.infer_normal_implied_vol(forward=f, ttm=t, strike=k, given_price=pr,
                                                                          optiontype=o) for f, t, k, pr, o in cases], nan=-1.0))
    put("rates_normal_price", [vop.compute_normal_price(forward=0.04, strike=k, ttm=1.5, vol=0.011, optiontype=o)
                               for k, o in ((0.03, "C"), (0.05, "C"), (0.035, "P"))])
    strikes = np.array([0.02, 0.03, 0.039, 0.04, 0.041, 0.05, 0.06])
    sabr = []
    for beta in (0.0, 0.5, 1.0):
        sabr += list(riv.calc_logsv_ivols(strikes, 0.04, 1.5, 0.012 if beta == 0.0 else 0.05, -0.3, 0.6, beta, 0.01))
        sabr += list(riv.calc_logsv_ivols(strikes, 0.04, 1.5, 0.011, 0.2, 0.4, beta, 0.01, is_alpha_atmvol=True))
    put("rates_sabr_ivols", sabr)
    put("rates_sabr_alpha", [riv.get_alpha(0.04, 1.5, 0.011, b, 0.2, 0.4, 0.01) for b in (0.0, 0.3, 0.7, 1.0)])
    mids = riv.calc_logsv_ivols(strikes, 0.04, 1.0, 0.012, -0.25, 0.5, 0.0, 0.0)
    pf = riv.cals_logsv_parab_fit(strikes, mids, 0.04, 0.0, 0.0)
    put("rates_sabr_parab", [pf["alpha"], pf["total_vol"], pf["rho"]])
    ff = riv.fit_logsv_ivols(strikes, mids, 0.04, 0.0, 0.0, 1.0)
    put("rates_sabr_fit", [ff["alpha"], ff["total_vol"], ff["rho"]])
    put("rates_sabr_deltas", riv.get_delta_at_strikes(strikes, 0.04, 1.0, 0.012, -0.25, 0.5, 0.0, 0.0,
                                                      optiontypes=np.array(["P", "P", "P", "C", "C", "C", "C"])))
    put("rates_sabr_strikes", riv.infer_strikes_from_deltas(np.array([-0.25, -0.1, 0.1, 0.25, 0.5]), 0.04, 0.25, 0.01, 0.0,
                                                            0.5, 0.0, 0.0).values)

    # bases
    ns = NelsonSiegel(meanrev=0.55, key_terms=np.array([2.0, 5.0, 10.0]))
    pe = CheyettePEND(mrv0=0.2, mrv_delta=0.3, key_terms=np.array([2.0, 5.0, 10.0]))
    ch = Cheyette1D(meanrev=0.03)
    mcov = np.array([[1.0, 0.3, -0.2], [0.3, 0.8, 0.1], [-0.2, 0.1, 0.5]]) * 1e-4
    for name, bs in (("ns", ns), ("pend", pe)):
        bx, by = bs.bond_coeffs(3.5)
        put(f"rates_basis_{name}", np.r_[bx, by, bs.get_basis(1.3), bs.get_aux_basis(1.3), bs.get_generating_matrix().ravel(),
                                         bs.get_aux_generating_matrix().ravel(), bs.get_matrix_B().ravel(),
                                         bs.calc_Omega(mcov)])
        rs = np.random.RandomState(3)
        x = rs.standard_normal((4, 3)) * 0.01
        y = np.abs(rs.standard_normal((4, bs.nb_aux_factors))) * 1e-4
        sw = rc.get_default_swap_term_structure(1.0, 4.0)
        v0, v1 = bs.swap_rate(1.0, sw, x, y, ccy="USD")
        put(f"rates_basis_{name}_state", np.r_[bs.bond(0.5, 2.5, x, y, "USD"), bs.bond(0.5, 2.5, x, y, "USD", m=1).ravel(),
                                               bs.annuity(1.0, sw, x, y, "USD"), v0, v1.ravel(),
                                               bs.libor_rate(0.5, 1.0, 1.25, x, y, "USD")])
    bx, by = ch.bond_coeffs(3.5)
    put("rates_basis_cheyette", np.r_[bx, by, ch.bond(0.5, 2.5, np.array([[0.01], [-0.02]]), np.array([[0.001], [0.002]]),
                                                       "USD")])

    # multi-factor parameters of the documented example
    def model_params(beta_scale=1.0, q=None):
        times = np.array([0.0, 1.0, 2.0, 3.0, 5.0])
        return MultiFactRateLogSvParams(sigma0=1.0, theta=1.0, kappa1=0.25, kappa2=0.5,
                                        beta=TermStructure.create_multi_fact_from_vec(times, beta_scale * np.full(3, 0.2)),
                                        volvol=TermStructure.create_from_scalar(times, 0.2), A=np.array([0.01, 0.01, 0.01]),
                                        R=np.array([[1.0, 0.99, 0.97], [0.99, 1.0, 0.98], [0.97, 0.98, 1.0]]),
                                        basis=NelsonSiegel(meanrev=0.55, key_terms=np.array([2.0, 5.0, 10.0])),
                                        ccy="USD", vol_interpolation="BY_YIELD", q=q)
    prm = model_params()
    put("rates_mf_derived", np.r_[prm.C[0].ravel(), prm.M[0].ravel(), prm.Omega[0]])
    tg = rc.generate_ttms_grid(np.array([2.0]))
    a, k0, k1, k2, be, vv, sw = prm.transform_QA_params(expiry=2.0, tenor=5.0, t_grid=tg)
    put("rates_mf_qa", np.r_[a.ravel(), k0, k1, k2, be.ravel(), vv, sw])
    kap = []
    for sc in (-4.0, -2.0, 1.0, 4.0):
        pp = model_params(sc)
        kap += [np.min(pp.transform_QA_params(expiry=2.0, tenor=t, t_grid=tg)[3]) for t in (2.0, 5.0, 10.0)]
    put("rates_mf_kappa2", kap)
    a, eta, k0, k1, k2, be, vv = prm.transform_QT_params(expiry=1.0, t_start=1.0, t_end=1.25,
                                                         t_grid=rc.generate_ttms_grid(np.array([1.0])))
    put("rates_mf_qt", np.r_[a.ravel(), eta.ravel(), k0, k1, k2])
    put("rates_mf_checks", [float(prm.check_QA_kappa2(expiry=2.0, tenor=5.0)), float(prm.check_QT_kappa2(t_start=1.0))])

    # single-factor parameters
    sts = np.array([0.0, 1.0, 3.0])
    sp = RateLogSvParams(sigma0=1.0, theta=1.0, kappa1=0.3, kappa2=0.4,
                         alpha=TermStructure(sts, np.array([0.009, 0.011])), b=TermStructure(sts, np.zeros(2)),
                         beta=TermStructure(sts, np.array([0.2, -0.1])), volvol=TermStructure(sts, np.array([0.3, 0.25])),
                         ccy="USD", basis=Cheyette1D(meanrev=0.03), term=3.0)
    tg1 = rc.generate_ttms_grid(np.array([1.5]))
    a, k0, k1, k2, be, vv, sw = sp.transform_QA_params(expiry=1.5, tenor=3.0, t_grid=tg1)
    put("rates_sf_qa", np.r_[a, k0, k1, k2, be, vv])
    a, dl, k0, k1, k2, be, vv = sp.transform_QT_params(expiry=1.5, t_start=1.5, t_end=1.75, t_grid=tg1)
    put("rates_sf_qt", np.r_[a, dl, k0, k1, k2])

    # affine expansion
    times = np.linspace(0.0, 0.25, 5)
    mi = dict(ttm=0.25, phi_grid=np.array([0.0 + 0.0j, -0.5 + 0.7j, -0.5 + 6.0j]), sigma0=0.2, q=0.25, times=times,
              a0=np.c_[0.01 + 0.004 * times, 0.02 - 0.01 * times ** 2], a1=0.015 + 0.01 * times, kappa0=0.1 * times,
              kappa1=np.full(times.size, 3.0) + times, kappa2=np.full(times.size, 8.0),
              beta=np.c_[-0.2 + times, 0.1 + 0.0 * times], volvol=np.full(times.size, 0.3) - 0.2 * times,
              b=np.full(times.size, 0.001))
    for und in (UnderlyingType.SWAP, UnderlyingType.FUTURES):
        for order in (ExpansionOrder.FIRST, ExpansionOrder.SECOND):
            for stiff in (False, True):
                at, lm = compute_logsv_a_mgf_grid(underlying_type=und, expansion_order=order, is_stiff_solver=stiff, **mi)
                put(f"rates_mgf_{und.name}_{order.name}_{int(stiff)}", np.r_[at.real.ravel(), at.imag.ravel(), lm.real, lm.imag])
    mm, ll, hh = func_a_ode_quadratic_terms(q=0.2, a0=np.array([0.01, 0.02]), a1=0.015, kappa0=0.1, kappa1=3.0, kappa2=8.0,
                                            beta=np.array([-0.2, 0.1]), volvol=0.3, b=0.001, phi=-0.5 + 0.7j,
                                            underlying_type=UnderlyingType.FUTURES, expansion_order=ExpansionOrder.SECOND)
    put("rates_quadratic", np.r_[mm.real.ravel(), ll.real.ravel(), ll.imag.ravel(), hh.real, hh.imag])

    # futures convexity and futures rates
    conv = []
    for st, order in ((rlp.FutSettleType.EURODOLLAR, ExpansionOrder.ZERO), (rlp.FutSettleType.EURODOLLAR, ExpansionOrder.FIRST),
                      (rlp.FutSettleType.SOFR, ExpansionOrder.ZERO)):
        b1, b2, h1, h2, h0 = rlp.futures_conv_adj(t_start=1.5, basis_type="NELSON-SIEGEL", params=prm, t0=0.25, Delta=0.25,
                                                  settlement_type=st, expansion_order=order)
        conv += list(b1) + list(b2) + [h1, h2, h0]
    put("rates_conv_adj", conv)
    fr = rlp.calc_futures_rate(ccy="USD", basis_type="NELSON-SIEGEL", params=prm, x0=np.array([0.001, -0.002, 0.0005]),
                               y0=np.full(8, 1e-5), sigma0=np.array([[1.1]]), t0=0.0, t_start=1.0, t_end=1.25, Delta=0.25,
                               settlement_type=rlp.FutSettleType.EURODOLLAR, expansion_order=ExpansionOrder.FIRST)
    put("rates_futures_rate", [fr[0][0], fr[1][0], fr[2][0], fr[3]])
    b1, b2, h1, h2, h0 = rlp.futures_conv_adj(t_start=1.0, basis_type="NELSON-SIEGEL", params=prm, t0=0.0, Delta=0.25,
                                              settlement_type=rlp.FutSettleType.EURODOLLAR,
                                              expansion_order=ExpansionOrder.ZERO, dense_output=True,
                                              t_grid=rc.generate_ttms_grid(np.array([1.0])))
    put("rates_conv_dense", np.r_[b1.ravel(), b2.ravel(), h1, h0])

    # double-exponential swaption and futures-option smiles
    def forwards(pp, expiry=2.0):
        x0 = np.zeros((1, 3)); y0 = np.zeros((1, 8))
        return np.array([np.ravel(pp.basis.swap_rate(t=expiry, ts_sw=rc.get_default_swap_term_structure(expiry, ten),
                                                      x=x0, y=y0, ccy=pp.ccy)[0])[0] for ten in (2.0, 5.0, 10.0)])
    for sc in (1.0, -2.0):
        pp = model_params(sc)
        fw = forwards(pp)
        ks = [f + np.linspace(-0.015, 0.015, 7) for f in fw]
        pr, vols = rlp.logsv_chain_de_pricer(params=pp, t_grid=rc.generate_ttms_grid(np.array([2.0])), ttms=np.array([2.0]),
                                             forwards=[np.array([f]) for f in fw], strikes_ttms=[[k] for k in ks],
                                             optiontypes_ttms=[np.repeat("C", 7)], expansion_order=ExpansionOrder.FIRST)
        put(f"rates_de_swaption_{sc}", np.r_[np.concatenate([np.asarray(p[0]) for p in pr]),
                                             np.concatenate([np.asarray(v[0]) for v in vols])])
    pp = model_params(1.0)
    fw = forwards(pp)
    ks = [f + np.linspace(-0.01, 0.01, 3) for f in fw]
    pr, vols = rlp.logsv_chain_de_pricer(params=pp, t_grid=rc.generate_ttms_grid(np.array([2.0])), ttms=np.array([2.0]),
                                         forwards=[np.array([f]) for f in fw], strikes_ttms=[[k] for k in ks],
                                         optiontypes_ttms=[np.repeat("C", 3)], expansion_order=ExpansionOrder.SECOND,
                                         is_stiff_solver=True)
    put("rates_de_swaption_second_bdf", np.r_[np.concatenate([np.asarray(p[0]) for p in pr]),
                                              np.concatenate([np.asarray(v[0]) for v in vols])])
    pq = model_params(1.0, q=1.0)
    fut = 0.045
    fks = fut + np.array([-0.01, 0.0, 0.01])
    for stiff in (False, True):
        pr, vols = rlp.logsv_chain_de_pricer(params=pq, t_grid=rc.generate_ttms_grid(np.array([1.0])), ttms=np.array([1.0]),
                                             forwards=[np.array([fut])], strikes_ttms=[[fks]], optiontypes_ttms=[np.repeat("C", 3)],
                                             underlying_type=UnderlyingType.FUTURES, expansion_order=ExpansionOrder.FIRST,
                                             is_stiff_solver=stiff)
        put(f"rates_de_futures_{int(stiff)}", np.r_[np.asarray(pr[0][0]), np.asarray(vols[0][0])])

    # Monte Carlo
    fw = forwards(prm)
    mp, mv, mu, md = calc_mc_vols(basis_type="NELSON-SIEGEL", params=prm, ttm=1.0, tenors=np.array([2.0, 5.0]),
                                  forwards=[np.array([fw[0]]), np.array([fw[1]])],
                                  strikes_ttms=[[fw[0] + np.array([-0.005, 0.0, 0.005])], [fw[1] + np.array([-0.005, 0.0, 0.005])]],
                                  optiontypes=np.array(["P", "C", "C"]), is_annuity_measure=False, nb_path=300)
    put("rates_mc_vols", np.r_[np.concatenate(mp), np.concatenate(mv), np.concatenate(mu), np.concatenate(md)])
    nbp = 50
    x0 = np.zeros((nbp, 3)); y0 = np.zeros((nbp, 8)); i0 = np.zeros(nbp); s0 = np.ones((nbp, 1))
    for meas, extra in ((rlp.Measure.ANNUITY, dict(ts_sw=rc.get_default_swap_term_structure(0.5, 2.0), T_fwd=None)),
                        (rlp.Measure.FORWARD, dict(ts_sw=None, T_fwd=1.5))):
        xs, ys, is_, ss = rlp.simulate_logsv_MF(ttms=np.array([0.5]), x0=x0.copy(), y0=y0.copy(), I0=i0.copy(),
                                                sigma0=s0.copy(), theta=prm.theta, kappa1=prm.kappa1, kappa2=prm.kappa2,
                                                ts=prm.ts, A=prm.A, R=prm.R, C=prm.C, Omega=prm.Omega, betaxs=prm.beta.xs,
                                                volvolxs=prm.volvol.xs, basis=prm.basis, ccy="USD", measure_type=meas,
                                                nb_path=nbp, seed=7, **extra)
        put(f"rates_mc_mf_{meas.name}", np.r_[xs[0].ravel(), ys[0].ravel(), is_[0], ss[0].ravel()])
    times = np.array([0.0, 1.0, 2.0, 3.0, 5.0])
    pd_ = MultiFactRateLogSvParams(sigma0=1.0, theta=1.0, kappa1=0.0, kappa2=0.0,
                                   beta=TermStructure.create_multi_fact_from_vec(times, np.zeros(3)),
                                   volvol=TermStructure.create_from_scalar(times, 0.0), A=np.array([0.01, 0.009, 0.008]),
                                   R=np.array([[1.0, 0.9, 0.8], [0.9, 1.0, 0.9], [0.8, 0.9, 1.0]]),
                                   basis=NelsonSiegel(meanrev=0.55, key_terms=np.array([2.0, 5.0, 10.0])), ccy="USD",
                                   vol_interpolation="BY_YIELD")
    xs, ys, is_, ss = rlp.simulate_logsv_MF(ttms=np.array([0.3]), x0=np.zeros((20, 3)), y0=np.zeros((20, 8)), I0=np.zeros(20),
                                            sigma0=np.ones((20, 1)), theta=1.0, kappa1=0.0, kappa2=0.0, ts=pd_.ts, A=pd_.A,
                                            R=pd_.R, C=pd_.C, Omega=pd_.Omega, betaxs=pd_.beta.xs, volvolxs=pd_.volvol.xs,
                                            basis=pd_.basis, ts_sw=None, T_fwd=None, ccy="USD", nb_path=20, seed=3,
                                            bxs=np.array([0.2, 0.1, 0.05]), params0=pd_)
    put("rates_mc_mf_dln", np.r_[xs[0].ravel(), ys[0].ravel(), is_[0]])
    fmc = rlp.simulate_logsv_futures_MF(ttm=0.5, sigma0=np.array([1.0]), theta=1.0, kappa1=0.25, kappa2=0.5, ts=prm.ts,
                                        A=np.zeros((4, 3, 3)), R=prm.R, B=prm.R, C=prm.C, Omega=prm.Omega, h1=0.0,
                                        betaxs=prm.beta.xs, volvolxs=prm.volvol.xs, basis=prm.basis, t_start=0.5,
                                        t_end=0.75, ccy="USD", nb_path=40, seed=5)
    put("rates_mc_futures", fmc)
    sx = dict(ttms=np.array([0.5]), x0=np.zeros((30, 1)), y0=np.zeros((30, 1)), I0=np.zeros(30), theta=1.0,
              kappa1=0.3, ts=sts, betaxs=np.array([0.2, -0.1]), volvolxs=np.array([0.3, 0.25]), basis=Cheyette1D(meanrev=0.03),
              ts_sw=rc.get_default_swap_term_structure(0.5, 2.0), ccy="USD", nb_path=30, seed=11)
    xs, ys, is_, qs, ss = rlp.simulate_logsv_x_vol(sigma0=np.ones((30, 1)), kappa2=0.4, axs=np.array([0.009, 0.011]),
                                                   bxs=np.array([0.0, 0.1]), **sx)
    put("rates_mc_cheyette", np.r_[xs[0].ravel(), ys[0].ravel(), is_[0], ss[0].ravel()])
    sx.update(x0=np.zeros(30), y0=np.zeros(30), betaxs=np.array([0.2, -0.1, 0.0]), volvolxs=np.array([0.3, 0.25, 0.25]))
    xs, ys, is_, qs, ss = rlp.simulate_logsv_x_vol(sigma0=np.full(30, 0.04), kappa2=0.0, axs=np.array([0.05, 0.06, 0.06]),
                                                   bxs=np.array([0.0, 0.1, 0.1]), is_heston=True, is_annuity_measure=True, **sx)
    put("rates_mc_heston", np.r_[xs[0], ys[0], is_[0]])


def section_rate_chains():
    from stochvolmodels.utils import rate_core as rc
    from stochvolmodels.data.option_chain import SwOptionChain, FutOptionChain
    from stochvolmodels.pricers.factor_hjm.rate_factor_basis import Cheyette1D, NelsonSiegel
    from stochvolmodels.pricers.factor_hjm.rate_logsv_params import MultiFactRateLogSvParams, TermStructure
    from stochvolmodels.pricers.factor_hjm import rate_logsv_pricer as rlp
    from stochvolmodels.models.logsv.affine_expansion import ExpansionOrder

    # swaption cube: 3 tenors x 2 expiries x 5 strikes
    tenors = np.array([2.0, 5.0, 10.0]); ttms = np.array([1.0, 2.0])
    fw = [np.array([0.040, 0.041]), np.array([0.042, 0.043]), np.array([0.044, 0.045])]
    ks = [[f + np.linspace(-0.01, 0.01, 5) for f in fwt] for fwt in fw]
    bid = [[0.009 + 0.001 * i + 0.0005 * j + 0.02 * (k - f) ** 2 * 100 for j, (k, f) in enumerate(zip(kt, fwt))]
           for i, (kt, fwt) in enumerate(zip(ks, fw))]
    ask = [[b + 0.0004 for b in bt] for bt in bid]
    ch = SwOptionChain(ccy="USD", ttms=ttms, tenors=tenors, ttms_ids=np.array(["1y", "2y"]),
                       tenors_ids=np.array(["2y", "5y", "10y"]), forwards=[f.copy() for f in fw],
                       strikes_ttms=[[k.copy() for k in kt] for kt in ks], bid_ivs=bid, ask_ivs=ask)
    mf = SwOptionChain.create_swaption_chain_MF(ccy="USD", tenors=tenors, tenors_ids=["2y", "5y", "10y"], ttms=ttms,
                                                ttms_ids=["1y", "2y"], forwards=[f.copy() for f in fw],
                                                strikes_ttms=[[k.copy() for k in kt] for kt in ks], ivs=bid, ticker="T")
    put("chains_sw_mf", np.r_[np.concatenate(mf.forwards), np.concatenate([np.concatenate(k) for k in mf.strikes_ttms])])
    r1 = ch.reduce_strikes(1)
    put("chains_sw_reduce_strikes", np.r_[np.concatenate([np.concatenate(k) for k in r1.strikes_ttms]),
                                          np.concatenate([np.concatenate(k) for k in r1.ask_ivs])])
    r2 = ch.reduce_ttms(["2y"]).reduce_tenors(["5y", "10y"])
    put("chains_sw_reduce", np.r_[r2.ttms, r2.tenors, np.concatenate(r2.forwards),
                                  np.concatenate([np.concatenate(k) for k in r2.strikes_ttms])])
    put("chains_sw_atm", np.concatenate(ch.get_chain_atm_vols()))
    put("chains_sw_vegas", np.r_[np.concatenate([np.concatenate(v) for v in ch.get_chain_vegas()]),
                                 np.concatenate([np.concatenate(v) for v in ch.get_chain_vegas(is_unit_ttm_vega=True)])])
    prices = [[0.004 + 0.001 * i + 0.002 * j - 0.3 * (k - f) * (k > f) + 0.2 * (f - k) * (k <= f) for j, (k, f) in
               enumerate(zip(kt, fwt))] for i, (kt, fwt) in enumerate(zip(ks, fw))]
    prices = [[np.maximum(p_, 1e-4) for p_ in pt] for pt in prices]
    put("chains_sw_model_ivols", np.nan_to_num(np.concatenate([np.concatenate(v) for v in
                                                               ch.compute_model_ivols_from_chain_data(prices)]), nan=-1.0))
    sl = SwOptionChain.get_slices_as_chain(ch, ["2y"])
    put("chains_sw_slices", np.r_[sl.ttms, np.concatenate(sl.forwards)])
    put("chains_pc_delta", SwOptionChain.remap_to_pc_delta(np.array([-0.9, -0.75, -0.5, -0.25, -0.1])))

    # futures-option chain with open interest
    fks = [np.array([0.03, 0.035, 0.04, 0.045, 0.05]), np.array([0.031, 0.036, 0.041, 0.046, 0.051])]
    fc = FutOptionChain(ccy="USD", ttms=np.array([0.5, 1.0]), forwards=np.array([0.04, 0.041]), strikes_ttms=fks,
                        ttms_ids=np.array(["6m", "1y"]), ivs_call_ttms=[np.array([0.012, 0.011, 0.010, 0.0105, 0.0112]),
                                                                       np.array([0.013, 0.012, 0.0115, 0.0118, 0.0124])],
                        ivs_put_ttms=[np.array([0.012, 0.011, 0.010, 0.0105, 0.0112]),
                                      np.array([0.013, 0.012, 0.0115, 0.0118, 0.0124])],
                        call_oi=[np.array([10.0, 50, 80, 30, 5]), np.array([20.0, 40, 90, 60, 1])],
                        put_oi=[np.array([30.0, 20, 10, 5, 1]), np.array([5.0, 3, 7, 2, 4])])
    ff = fc.filter_by_oi(3, True)
    put("chains_fut_filter", np.r_[np.concatenate(ff.strikes_ttms), np.concatenate(ff.ivs_call_ttms)])
    put("chains_fut_vegas", np.concatenate(fc.get_chain_vegas()))
    fc2 = FutOptionChain(ccy="USD", ttms=fc.ttms, forwards=fc.forwards, strikes_ttms=fks, ttms_ids=fc.ttms_ids,
                         ivs_call_ttms=fc.ivs_call_ttms, ivs_put_ttms=fc.ivs_put_ttms)
    rr = fc2.reduce_ttms(["1y"])
    put("chains_fut_reduce", np.r_[rr.ttms, rr.forwards, np.concatenate(rr.strikes_ttms)])

    # chain pricers
    def model_params(q=None):
        times = np.array([0.0, 1.0, 2.0, 3.0, 5.0])
        return MultiFactRateLogSvParams(sigma0=1.0, theta=1.0, kappa1=0.25, kappa2=0.5,
                                        beta=TermStructure.create_multi_fact_from_vec(times, np.full(3, 0.2)),
                                        volvol=TermStructure.create_from_scalar(times, 0.2), A=np.array([0.01, 0.01, 0.01]),
                                        R=np.array([[1.0, 0.99, 0.97], [0.99, 1.0, 0.98], [0.97, 0.98, 1.0]]),
                                        basis=NelsonSiegel(meanrev=0.55, key_terms=np.array([2.0, 5.0, 10.0])),
                                        ccy="USD", vol_interpolation="BY_YIELD", q=q)
    prm = model_params()
    x0 = np.zeros((1, 3)); y0 = np.zeros((1, 8))
    fws = [np.array([np.ravel(prm.basis.swap_rate(t=2.0, ts_sw=rc.get_default_swap_term_structure(2.0, t), x=x0, y=y0,
                                                  ccy="USD")[0])[0]]) for t in (2.0, 5.0, 10.0)]
    cube = SwOptionChain(ccy="USD", ttms=np.array([2.0]), tenors=np.array([2.0, 5.0, 10.0]), ttms_ids=np.array(["2y"]),
                         tenors_ids=np.array(["2y", "5y", "10y"]), forwards=fws,
                         strikes_ttms=[[f + np.array([-0.01, 0.0, 0.01])] for f in fws],
                         bid_ivs=[[np.full(3, 0.009)] for _ in fws], ask_ivs=[[np.full(3, 0.011)] for _ in fws])
    vols = rlp.RateLogSVPricer().price_chain(cube, prm, t_grid=rc.generate_ttms_grid(np.array([2.0])), idxs=slice(0, 1))
    put("chains_sw_pricer", np.concatenate([np.asarray(v[0]) for v in vols]))
    pq = model_params(q=1.0)
    fut = FutOptionChain(ccy="USD", ttms=np.array([1.0]), forwards=np.array([0.045]),
                         strikes_ttms=[np.array([0.035, 0.045, 0.055])], ttms_ids=np.array(["1y"]),
                         ivs_call_ttms=[np.full(3, 0.01)], ivs_put_ttms=[np.full(3, 0.01)])
    vols = rlp.RateFutLogSVPricer().price_chain(fut, pq, t_grid=rc.generate_ttms_grid(np.array([1.0])), idxs=slice(0, 1))
    put("chains_fut_pricer", np.asarray(vols[0][0]))

    # broken Python helpers, run with the same fixes patched in memory
    tenor = 3.0
    orig_sched = rlp.get_default_swap_term_structure
    orig_term = rlp.calculate_swap_rate_terminal
    orig_xvt = rlp.simulate_logsv_x_vol_terminal
    orig_conv = rlp.futures_conv_adj
    orig_fut = rlp.calc_futures_rate
    basis = Cheyette1D(meanrev=0.03)
    try:
        rlp.get_default_swap_term_structure = lambda expiry, tenor_=tenor: orig_sched(expiry, tenor_)
        s_ap = rlp.simulate_logsv_swap_approx_terminal(ttm=0.5, sigma0=np.array([1.0]), theta=1.0, kappa1=0.3, kappa2=0.4,
                                                       ts=np.array([0.0, 1.0, 3.0]), axs=np.array([0.009, 0.011, 0.012]),
                                                       betaxs=np.array([0.2, -0.1, 0.0]),
                                                       volvolxs=np.array([0.3, 0.25, 0.25]), seed=9, nb_path=40)
        put("chains_swap_approx", s_ap)
        state = {}

        def term_fixed(ttm, x0_, y0_, I0_):
            return orig_term(ttm, x0_, y0_, I0_, orig_sched(ttm, tenor))

        def xvt_fixed(ttm, x0, y0, I0, sigma0, theta, kappa1, kappa2, ts, axs, bxs, betaxs, volvolxs, lamda=None,
                      nb_path=100000, seed=None, is_annuity_measure=False, **kw):
            res = rlp.simulate_logsv_x_vol(ttms=np.array([ttm]), x0=x0.reshape(-1, 1), y0=y0.reshape(-1, 1), I0=I0,
                                           sigma0=sigma0.reshape(-1, 1), theta=theta, kappa1=kappa1, kappa2=kappa2, ts=ts,
                                           axs=axs, bxs=bxs, betaxs=betaxs, volvolxs=volvolxs, basis=basis,
                                           ts_sw=orig_sched(ttm, tenor), ccy="USD", nb_path=nb_path, seed=seed,
                                           is_annuity_measure=is_annuity_measure)
            return res[0][-1].ravel(), res[1][-1].ravel(), res[2][-1].ravel(), None, res[4][-1].ravel()

        rlp.calculate_swap_rate_terminal = term_fixed
        rlp.simulate_logsv_x_vol_terminal = xvt_fixed
        ttms_c = np.array([0.5, 1.0])
        kss = [np.array([0.035, 0.04, 0.045]), np.array([0.035, 0.04, 0.045])]
        typs = [np.array(["P", "C", "C"])] * 2
        pr, sd = rlp.logsv_mc_chain_pricer(sigma0=1.0, theta=1.0, kappa1=0.3, kappa2=0.4, ts=np.array([0.0, 1.0, 3.0]),
                                           axs=np.array([0.009, 0.011]), bxs=np.array([0.0, 0.1]), betaxs=np.array([0.2, -0.1]),
                                           volvolxs=np.array([0.3, 0.25]), ttms=ttms_c, forwards=np.array([0.04, 0.04]),
                                           strikes_ttms=kss, optiontypes_ttms=typs, nb_path=60, seed=4)
        put("chains_mc_chain_exact", np.r_[np.concatenate(pr), np.concatenate(sd)])
        pr, sd = rlp.logsv_mc_chain_pricer(sigma0=1.0, theta=1.0, kappa1=0.3, kappa2=0.4, ts=np.array([0.0, 1.0, 3.0]),
                                           axs=np.array([0.009, 0.011, 0.012]), bxs=np.zeros(3),
                                           betaxs=np.array([0.2, -0.1, 0.0]), volvolxs=np.array([0.3, 0.25, 0.25]),
                                           ttms=ttms_c, forwards=np.array([0.04, 0.04]), strikes_ttms=kss,
                                           optiontypes_ttms=typs, nb_path=60, seed=4, is_approx_dynamics=True)
        put("chains_mc_chain_approx", np.r_[np.concatenate(pr), np.concatenate(sd)])
        xs = np.random.RandomState(2).standard_normal(20) * 0.01
        ys = np.abs(np.random.RandomState(3).standard_normal(20)) * 1e-4
        is_ = np.random.RandomState(4).standard_normal(20) * 0.02
        pr, sd = rlp.compute_mc_vars_payoff(1.0, xs, ys, is_, np.array([0.03, 0.04, 0.05]), np.array(["P", "C", "C"]),
                                            is_annuity_measure=True)
        put("chains_mc_vars_payoff", np.r_[pr, sd])

        def conv_fixed(*args, **kw):
            if kw:  # keyword calls (calc_futures_rate) are already correct
                return orig_conv(*args, **kw)
            t_start, basis_type, params, t0, Delta, expansion_order, dense_output, t_grid = args
            return orig_conv(t_start, basis_type, params, t0, Delta, rlp.FutSettleType.EURODOLLAR, expansion_order,
                             dense_output, t_grid)

        def fut_fixed(ttm=None, **kw):
            kw["x0"] = np.ravel(kw["x0"]); kw["y0"] = np.ravel(kw["y0"])
            return orig_fut(settlement_type=rlp.FutSettleType.EURODOLLAR, **kw)

        rlp.futures_conv_adj = conv_fixed
        rlp.calc_futures_rate = fut_fixed
        f2 = rlp.simulate_logsv_futures_MF2(prm, ttm=0.5, t_start=0.5, t_end=0.75, basis_type="NELSON-SIEGEL", nb_path=30,
                                            seed=6)
        put("chains_futures_mf2", np.ravel(f2))
        f2 = rlp.simulate_logsv_futures_MF2(prm, ttm=0.5, t_start=0.5, t_end=0.75, basis_type="NELSON-SIEGEL", nb_path=30,
                                            seed=6, f0=0.05)
        put("chains_futures_mf2_f0", np.ravel(f2))
    finally:
        rlp.get_default_swap_term_structure = orig_sched
        rlp.calculate_swap_rate_terminal = orig_term
        rlp.simulate_logsv_x_vol_terminal = orig_xvt
        rlp.futures_conv_adj = orig_conv
        rlp.calc_futures_rate = orig_fut


def nan_to(x, fill=-1.0):
    x = np.asarray(x, dtype=float).copy()
    x[np.isnan(x)] = fill
    return x


def est_positions(index, stamps):
    """1-based positions of timestamps in index, 0 for None."""
    return [0 if t is None else int(index.get_loc(t)) + 1 for t in stamps]


def section_estimation():
    import warnings
    from stochvolmodels.estimation import (
        OhlcEstimatorType as OT, estimate_ohlc_variances, estimate_hf_ohlc_vol,
        make_forward_variance_target, make_forward_volatility_target, build_volatility_features,
        ForecastHorizon, VolatilityForecastModel as VM, VolForecastConfig, fit_volatility_forecaster,
        predict_volatility_forecaster, walk_forward_volatility_forecast, evaluate_volatility_forecast,
        compare_volatility_forecasts,
    )
    from stochvolmodels.estimation.ohlc import _annualization_factor

    # synthetic daily OHLC bars with stochastic volatility and two missing bars
    rng = np.random.RandomState(11)
    n = 320
    idx = pd.bdate_range("2021-01-04", periods=n)
    logsig = np.log(0.012) + np.zeros(n)
    for i in range(1, n):
        logsig[i] = np.log(0.012) + 0.95 * (logsig[i - 1] - np.log(0.012)) + 0.15 * rng.randn()
    sig = np.exp(logsig)
    ret = sig * rng.randn(n)
    close = 100.0 * np.exp(np.cumsum(ret))
    open_ = np.concatenate(([100.0], close[:-1])) * np.exp(0.2 * sig * rng.randn(n))
    high = np.maximum(open_, close) * np.exp(np.abs(rng.randn(n)) * sig * 0.6)
    low = np.minimum(open_, close) * np.exp(-np.abs(rng.randn(n)) * sig * 0.6)
    for a in (open_, high, low, close):
        a[[100, 101]] = np.nan
    df = pd.DataFrame({"open": open_, "high": high, "low": low, "close": close}, index=idx)
    for k, a in (("open", open_), ("high", high), ("low", low), ("close", close)):
        put(f"est_in_{k}", a)

    var4 = estimate_ohlc_variances(df)
    put("est_ohlc_variances", nan_to(var4.to_numpy().ravel(order="F")))
    put("est_ohlc_short", nan_to(estimate_ohlc_variances(df.iloc[:1]).to_numpy().ravel(order="F")))

    # intraday bars: eight hourly bars on each of six weekdays, then on eight calendar days
    hrng = np.random.RandomState(5)

    def hourly(days):
        stamps = [d + pd.Timedelta(hours=9 + h) for d in days for h in range(8)]
        m = len(stamps)
        c = 50.0 * np.exp(np.cumsum(0.003 * hrng.randn(m)))
        o = np.concatenate(([50.0], c[:-1]))
        hi = np.maximum(o, c) * np.exp(0.002 * np.abs(hrng.randn(m)))
        lo = np.minimum(o, c) * np.exp(-0.002 * np.abs(hrng.randn(m)))
        return pd.DataFrame({"open": o, "high": hi, "low": lo, "close": c}, index=pd.DatetimeIndex(stamps))

    hb = hourly(pd.bdate_range("2021-03-01", periods=6))
    hc = hourly(pd.date_range("2021-03-04", periods=8))
    for name, h in (("b", hb), ("c", hc)):
        for k in ("open", "high", "low", "close"):
            put(f"est_hf_{name}_{k}", h[k].to_numpy())
        put(f"est_hf_{name}_bardates", [int(t.strftime("%Y%m%d")) for t in h.index])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v1 = estimate_hf_ohlc_vol(hb)
        v2 = estimate_hf_ohlc_vol(hb, OT.GARMAN_KLASS, annualization_factor=100.0)
        v3 = estimate_hf_ohlc_vol(hc, OT.ROGERS_SATCHELL, annualization_factor=2016.0, agg_freq=None,
                                  is_exclude_weekends=True)
        v4 = estimate_hf_ohlc_vol(hc, OT.CLOSE_TO_CLOSE, agg_freq="D", annualization_factor=365.0,
                                  is_exclude_weekends=True)
        put("est_hf_b", nan_to(v1.to_numpy()))
        put("est_hf_b_dates", [int(t.strftime("%Y%m%d")) for t in v1.index])
        put("est_hf_gk", nan_to(v2.to_numpy()))
        put("est_hf_rs_noagg", nan_to(v3.to_numpy()))
        put("est_hf_c2c_d", nan_to(v4.to_numpy()))
        put("est_hf_c2c_d_dates", [int(t.strftime("%Y%m%d")) for t in v4.index])
        freqs = ["B", "D", "W-FRI", "ME", "2B", "15MIN", "H", "QS", "ys", "C", "XYZ", "3", "W-", ""]
        put("est_annualization", [_annualization_factor(f if f else None) for f in freqs])

    pv = var4["parkinson"]
    h5 = ForecastHorizon("1w", 5)
    put("est_target_var", nan_to(make_forward_variance_target(pv, h5, 252.0).to_numpy()))
    put("est_target_vol", nan_to(make_forward_volatility_target(pv, ForecastHorizon("3d", 3), 365.0).to_numpy()))

    two = var4[["parkinson", "rogers_satchell"]]
    adj = np.log(df["close"]).diff()
    fvol = build_volatility_features(two, adj, windows=(1, 5, 21), lags=(1, 2))
    fvar = build_volatility_features(two, None, windows=(5, 1, 10), lags=(), annualization_factor=260.0,
                                     feature_space="variance")
    put("est_features_vol", nan_to(fvol.to_numpy().ravel(order="F")))
    put("est_features_var", nan_to(fvar.to_numpy().ravel(order="F")))
    print("feature columns:", list(fvol.columns), list(fvar.columns))

    tvol = make_forward_volatility_target(pv, h5, 252.0)
    tvar = make_forward_variance_target(pv, h5, 252.0)
    nnls_names = ("parkinson_current_vol", "parkinson_lwma5_vol", "rogers_satchell_mean21_vol",
                  "downside_return_current_vol", "parkinson_lag2_vol")
    cases = [
        ("mean", VM.EXPANDING_MEAN, VolForecastConfig(), fvol, tvol),
        ("pers", VM.PERSISTENCE, VolForecastConfig(("parkinson_mean5_vol",)), fvol, tvol),
        ("ewma", VM.EWMA, VolForecastConfig(("parkinson_current_vol",), ewma_decay=0.9), fvol, tvol),
        ("har", VM.HAR, VolForecastConfig(("parkinson_current_var", "parkinson_mean5_var",
                                            "parkinson_mean10_var"), forecast_space="variance"), fvar, tvar),
        ("nnls", VM.POOLED_OHLC_NNLS, VolForecastConfig(nnls_names), fvol, tvol),
    ]
    for name, model, cfg, feats, tgt in cases:
        fit = fit_volatility_forecaster(feats.iloc[:250], tgt.iloc[:250], model, cfg)
        put(f"est_fit_{name}", nan_to([fit.intercept, *fit.coefficients, fit.residual_sum_squares,
                                       fit.n_obs, idx.get_loc(fit.training_start) + 1,
                                       idx.get_loc(fit.training_end) + 1,
                                       np.nan if fit.ewma_state is None else fit.ewma_state]))
        rows = feats.iloc[260:300]
        pred = predict_volatility_forecaster(fit, rows)
        put(f"est_pred_{name}", pred.to_frame().to_numpy().ravel(order="F"))

    results = {}
    wf = [("mean", None), ("pers", None), ("ewma", 80), ("har", None), ("har", 100), ("nnls", None)]
    for name, window in wf:
        _, model, cfg, feats, _ = [c for c in cases if c[0] == name][0]
        res = walk_forward_volatility_forecast(feats, pv, h5, model, cfg, annualization_factor=252.0,
                                               min_train_size=60, refit_every=20, window=window)
        key = f"est_wf_{name}" + ("" if window is None else f"_w{window}")
        results[key] = res
        put(key + "_pred", nan_to(np.concatenate((res.predicted_variances, res.predicted_volatilities))))
        put(key + "_real", nan_to(np.concatenate((res.realized_variances, res.realized_volatilities))))
        ids = [0 if r is None else r + 1 for r in res.refit_ids]
        put(key + "_meta", [*ids, *est_positions(idx, res.training_starts), *est_positions(idx, res.training_ends),
                            *[0 if v is None else v for v in res.training_n_obs],
                            *est_positions(idx, res.target_starts), *est_positions(idx, res.target_ends)])
        put(key + "_refits", est_positions(idx, res.refit_origins))
        put(key + "_fits", nan_to([x for f in res.fits for x in (f.intercept, *f.coefficients, f.residual_sum_squares,
                                   f.n_obs, np.nan if f.ewma_state is None else f.ewma_state)]))
        ev = evaluate_volatility_forecast(res)
        put(key + "_eval", [ev.n_obs, ev.volatility_rmse, ev.volatility_mae, ev.volatility_bias, ev.variance_mse,
                            ev.variance_qlike])
    base = results["est_wf_mean"]
    for key in ("est_wf_pers", "est_wf_ewma_w80", "est_wf_har", "est_wf_nnls"):
        cp = compare_volatility_forecasts(results[key], base, variance_floor=1e-6)
        put(key + "_cmp", [cp.n_obs, cp.volatility_rmse_gain, cp.volatility_mae_gain,
                           cp.absolute_volatility_bias_gain, cp.variance_mse_gain, cp.variance_qlike_gain])


if __name__ == "__main__":
    section, path = sys.argv[1], sys.argv[2]
    with open(path, "w") as OUT:
        {"core": section_core, "controlled": section_controlled, "calib": section_calib,
         "prepared": section_prepared, "pde": section_pde, "jumps": section_jumps,
         "lsv": section_lsv, "terminal": section_terminal,
         "hawkes": section_hawkes, "regime": section_regime,
         "discrete": section_discrete,
         "products": section_products,
         "solvers": section_solvers,
         "fitters": section_fitters,
         "rough": section_rough,
         "rates": section_rates,
         "rate_chains": section_rate_chains,
         "estimation": section_estimation}[section]()
    print(f"wrote section {section} to {path}")
