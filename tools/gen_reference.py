"""Generate reference values from the Python StochVolModels package for the Fortran tests.

Usage (package source on PYTHONPATH):
    python tools/gen_reference.py SECTION OUTPUT

SECTION is one of
    core        legacy Fourier prices, IVs, densities, backbone, Heston, fixed-random MC (fast)
    controlled  controlled Fourier quadrature prices, plans and calibration Jacobians
    calib       legacy and controlled calibrations (slow: scipy solve_ivp per node)
    prepared    prepared Fourier grids: scenario prices, state sensitivities, forward greeks, refinement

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
    except fq.QuadratureError:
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
    # inverse measure LogSV slice with inverse option codes
    params = LOGSV_SETS["alt"]
    inv = OptionChain.slice_to_chain(0.5, 1.0, np.array([0.8, 0.9, 1.0, 1.1, 1.2, 1.3]),
                                     np.array(["IP", "IP", "IC", "C", "P", "IC"]), 0.98)
    grid = LogSVPricer().prepare_fourier(inv, params, is_spot_measure=False)
    put_grid("pl_inv", grid)
    attempt("pl_inv_price", lambda: grid.price_chain(inv))
    attempt("pl_inv_greeks", lambda: grid.forward_greeks(inv, delta_atol=1e-4, gamma_atol=1e-4))


if __name__ == "__main__":
    section, path = sys.argv[1], sys.argv[2]
    with open(path, "w") as OUT:
        {"core": section_core, "controlled": section_controlled, "calib": section_calib,
         "prepared": section_prepared}[section]()
    print(f"wrote section {section} to {path}")
