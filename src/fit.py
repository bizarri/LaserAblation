"""
Fitting routines for calibrating ablation material parameters.

Supports three observation types:
  * Scalar width   — groove full-width at a given (v, E)
  * Scalar depth   — ablation depth per pass at a given (v, E)
  * 1-D profile    — full depth trace d(y) perpendicular to scan
                     (inverse problem: fits the entire groove shape)

Usage
-----
    from src.fit import load_measurements, run_fit

    data = load_measurements("config/measurements.toml")
    result = run_fit(data, f_rep_Hz=1000)
"""

import numpy as np
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from scipy.optimize import least_squares
import emcee

from src.model import ablation_depth_per_pass, groove_width, profile_1d


# ====================================================================
# Data containers
# ====================================================================

@dataclass
class ScalarRow:
    """A single scalar observation: width or depth at known (v, E)."""
    v_um_s: float
    E_uJ: float
    depth_um: float | None = None
    width_um: float | None = None


@dataclass
class ProfileRow:
    """A full 1-D profile trace d(y) perpendicular to the scan."""
    v_um_s: float
    E_uJ: float
    y_um: np.ndarray
    depth_um: np.ndarray


@dataclass
class MeasurementData:
    description: str
    scalar_rows: list[ScalarRow] = field(default_factory=list)
    profiles: list[ProfileRow] = field(default_factory=list)
    # Overrides / hints
    w0_um: float | None = None
    f_rep_Hz: float | None = None
    # Which parameters to fit
    fit_params: list[str] = field(default_factory=lambda: ["Fth1", "delta"])
    # Starting guesses for fitted params (others are fixed)
    Fth1_guess: float = 1.0
    delta_guess: float = 0.2
    xi_guess: float = 0.8
    w0_guess: float = 1.0
    # MCMC / Bayesian settings
    n_walkers: int = 32
    n_steps: int = 5000
    n_burn: int = 1000
    # Beam profile (overrides laser config if set)
    beam_profile: str = "gaussian"
    super_gaussian_p: float = 2.0


_ALL_PARAMS = ["w0_um", "Fth1", "delta", "xi", "super_gaussian_p"]
_ALL_PROFILES = ["gaussian", "tophat", "super_gaussian"]


# ====================================================================
# Loader
# ====================================================================

def load_measurements(path: str | Path) -> MeasurementData:
    """Load a measurements.toml file."""
    with open(path, "rb") as f:
        raw = tomllib.load(f)

    info = raw.get("info", {})
    laser = raw.get("laser", {})
    fit_cfg = raw.get("fit", {})

    beam_cfg = raw.get("beam", laser.get("beam", {}))
    if isinstance(beam_cfg, dict):
        beam_profile = beam_cfg.get("type", "gaussian")
        super_gaussian_p = beam_cfg.get("exponent_p", 2.0)
    else:
        beam_profile = "gaussian"
        super_gaussian_p = 2.0

    data = MeasurementData(
        description=info.get("description", ""),
        w0_um=laser.get("w0_um"),
        f_rep_Hz=laser.get("f_rep_Hz"),
        fit_params=fit_cfg.get("params", ["Fth1", "delta"]),
        Fth1_guess=fit_cfg.get("Fth1_guess", 1.0),
        delta_guess=fit_cfg.get("delta_guess", 0.2),
        xi_guess=fit_cfg.get("xi_guess", 0.8),
        w0_guess=fit_cfg.get("w0_um", laser.get("w0_um", 1.0)),
        n_walkers=fit_cfg.get("n_walkers", 32),
        n_steps=fit_cfg.get("n_steps", 5000),
        n_burn=fit_cfg.get("n_burn", 1000),
        beam_profile=beam_profile,
        super_gaussian_p=super_gaussian_p,
    )

    # Prior configuration (optional, with defaults)
    priors = raw.get("priors", {})
    data.prior_Fth1 = priors.get("Fth1", {"dist": "LogNormal", "mu": 0.0, "sigma": 1.0})
    data.prior_delta = priors.get("delta", {"dist": "LogNormal", "mu": -1.6, "sigma": 1.0})
    data.prior_xi = priors.get("xi", {"dist": "Uniform", "low": 0.5, "high": 1.0})

    for row in raw.get("rows", []):
        data.scalar_rows.append(ScalarRow(
            v_um_s=row["v_um_s"],
            E_uJ=row["E_uJ"],
            depth_um=row.get("depth_um"),
            width_um=row.get("width_um"),
        ))

    for prof in raw.get("profiles", []):
        arr = np.array(prof["data"], dtype=float)
        data.profiles.append(ProfileRow(
            v_um_s=prof["v_um_s"],
            E_uJ=prof["E_uJ"],
            y_um=arr[:, 0],
            depth_um=arr[:, 1],
        ))

    return data


# ====================================================================
# Residual function  (used by least_squares)
# ====================================================================

def _residuals(fit_vals, fit_names, fixed, scalars, profiles, f_rep,
               profile, p):
    """Return flattened residual vector (obs - pred) for all observations."""
    params = fixed.copy()
    params.update(zip(fit_names, fit_vals))

    residuals = []

    # --- scalar rows ---
    for s in scalars:
        E_J = s.E_uJ * 1e-6
        if s.width_um is not None:
            pred = groove_width(E_J, params["w0_um"], f_rep, s.v_um_s,
                                params["Fth1"], params["delta"], params["xi"],
                                profile, p)
            residuals.append(pred - s.width_um)
        if s.depth_um is not None:
            pred = ablation_depth_per_pass(E_J, params["w0_um"], f_rep,
                                           s.v_um_s, params["Fth1"],
                                           params["delta"], params["xi"],
                                           profile, p)[0]
            residuals.append(pred - s.depth_um)

    # --- profiles ---
    for prof in profiles:
        E_J = prof.E_uJ * 1e-6
        pred = profile_1d(prof.y_um, E_J, params["w0_um"], f_rep, prof.v_um_s,
                          params["Fth1"], params["delta"], params["xi"],
                          profile, p)
        residuals.extend(pred - prof.depth_um)

    return np.array(residuals)


# ====================================================================
# Fitter
# ====================================================================

def run_fit(data: MeasurementData, f_rep_Hz: float,
            w0_fixed: float | None = None):
    """
    Run nonlinear least-squares fit.

    Parameters
    ----------
    data : MeasurementData
        Loaded measurement data (may contain scalar rows and/or profiles).
    f_rep_Hz : float
        Laser repetition rate [Hz].
    w0_fixed : float, optional
        Override beam waist [um]; otherwise taken from data or laser.

    Returns
    -------
    dict with keys: popt, pcov, perr, fit_params, fixed, n_data, n_fit,
                    y_obs, y_pred, success, msg
    """
    # --- Which params to fit vs fix ---
    fit_names = list(data.fit_params)
    fixed = {}
    for p in _ALL_PARAMS:
        if p not in fit_names:
            val = None
            # try attribute on data (e.g. data.xi_guess)
            attr = f"{p.replace('_um', '').replace('_Hz', '')}_guess"
            if hasattr(data, attr):
                val = getattr(data, attr)
            if val is None and hasattr(data, p):
                val = getattr(data, p)
            if val is None:
                val = {"w0_um": 1.0, "Fth1": 1.0, "delta": 0.2, "xi": 0.8}.get(p, 1.0)
            fixed[p] = val

    if w0_fixed is not None:
        fixed["w0_um"] = w0_fixed

    # Starting guesses for fitted params
    p0 = []
    for p in fit_names:
        val = None
        attr = f"{p.replace('_um', '').replace('_Hz', '')}_guess"
        if hasattr(data, attr):
            val = getattr(data, attr)
        if val is None:
            val = fixed.get(p, 1.0)
        p0.append(val)

    # --- Count data points ---
    n_scalar = sum(
        (1 if r.width_um is not None else 0) + (1 if r.depth_um is not None else 0)
        for r in data.scalar_rows
    )
    n_profile = sum(len(p.depth_um) for p in data.profiles)
    n_data = n_scalar + n_profile

    if n_data == 0:
        return {"error": "No data points found"}

    # --- Build bounds matching fit_names ---
    _BOUNDS = {"w0_um": (0.1, 5.0), "Fth1": (0.01, 20.0),
               "delta": (0.01, 5.0), "xi": (0.5, 1.0)}
    lb = [_BOUNDS[p][0] for p in fit_names]
    ub = [_BOUNDS[p][1] for p in fit_names]

    profile = getattr(data, "beam_profile", "gaussian")
    sg_p = getattr(data, "super_gaussian_p", 2.0)

    # --- Run optimisation ---
    result = least_squares(
        _residuals, p0,
        args=(fit_names, fixed, data.scalar_rows, data.profiles, f_rep_Hz,
              profile, sg_p),
        bounds=(lb, ub),
        max_nfev=20000,
    )

    popt = result.x

    # Covariance from Jacobian
    try:
        J = result.jac
        resid = result.fun
        DOF = max(n_data - len(p0), 1)
        pcov = np.linalg.inv(J.T @ J) * (np.sum(resid ** 2) / DOF)
        perr = np.sqrt(np.diag(pcov))
    except Exception:
        pcov = np.full((len(p0), len(p0)), np.nan)
        perr = np.full(len(p0), np.nan)

    # Build predictions
    params_full = fixed.copy()
    params_full.update(zip(fit_names, popt))

    y_obs_list = []
    y_pred_list = []
    for s in data.scalar_rows:
        E_J = s.E_uJ * 1e-6
        if s.width_um is not None:
            y_obs_list.append(s.width_um)
            y_pred_list.append(groove_width(
                E_J, params_full["w0_um"], f_rep_Hz, s.v_um_s,
                params_full["Fth1"], params_full["delta"], params_full["xi"],
                profile, sg_p))
        if s.depth_um is not None:
            y_obs_list.append(s.depth_um)
            y_pred_list.append(ablation_depth_per_pass(
                E_J, params_full["w0_um"], f_rep_Hz, s.v_um_s,
                params_full["Fth1"], params_full["delta"], params_full["xi"],
                profile, sg_p)[0])
    for prof in data.profiles:
        E_J = prof.E_uJ * 1e-6
        pred = profile_1d(prof.y_um, E_J, params_full["w0_um"], f_rep_Hz,
                          prof.v_um_s, params_full["Fth1"],
                          params_full["delta"], params_full["xi"],
                          profile, sg_p)
        y_obs_list.extend(prof.depth_um)
        y_pred_list.extend(pred)

    return {
        "popt": popt,
        "pcov": pcov,
        "perr": perr,
        "fit_params": fit_names,
        "fixed": fixed,
        "f_rep_Hz": f_rep_Hz,
        "beam_profile": profile,
        "super_gaussian_p": sg_p,
        "n_data": n_data,
        "n_fit": len(p0),
        "y_obs": np.array(y_obs_list),
        "y_pred": np.array(y_pred_list),
        "success": result.success,
        "msg": result.message,
    }


# ====================================================================
# Reporting
# ====================================================================

def print_result(result: dict):
    """Pretty-print the fit result."""
    if "error" in result:
        print(f"  Fit failed: {result['error']}")
        return

    print("\n" + "=" * 78)
    print("Fit result")
    print("=" * 78)
    for name, val, err in zip(result["fit_params"], result["popt"], result["perr"]):
        print(f"  {name:12s} = {val:8.4f}  +/-  {err:.4f}")
    beam = result.get("beam_profile", "gaussian")
    print(f"  Beam profile:         {beam}", end="")
    if beam == "super_gaussian":
        print(f" (p={result['super_gaussian_p']:.1f})")
    else:
        print()
    print("  --- fixed ---")
    for name, val in result["fixed"].items():
        if name not in result["fit_params"]:
            print(f"  {name:12s} = {val:8.4f}  (fixed)")
    residuals = result["y_obs"] - result["y_pred"]
    rms = np.sqrt(np.mean(residuals ** 2))
    print(f"\n  RMS residual:    {rms:.4f}")
    print(f"  Data points:     {result['n_data']}")
    print(f"  Fitted params:   {result['n_fit']}")
    print(f"  Converged:       {result['success']}")


# ====================================================================
# Bayesian MCMC
# ====================================================================

def _ln_prior(fit_vals, fit_names, priors):
    """Log of prior probability P(params)."""
    lp = 0.0
    for name, val in zip(fit_names, fit_vals):
        pr = priors.get(f"prior_{name}", {})
        dist = pr.get("dist", "Uniform")
        if dist == "Uniform":
            lo, hi = pr.get("low", 0.0), pr.get("high", 10.0)
            if lo <= val <= hi:
                lp += -np.log(hi - lo)
            else:
                return -np.inf
        elif dist == "LogNormal":
            mu, sigma = pr.get("mu", 0.0), pr.get("sigma", 1.0)
            if val <= 0:
                return -np.inf
            lp += -0.5 * ((np.log(val) - mu) / sigma) ** 2 - np.log(val * sigma * np.sqrt(2 * np.pi))
        elif dist == "Normal":
            mu, sigma = pr.get("mu", 0.0), pr.get("sigma", 1.0)
            lp += -0.5 * ((val - mu) / sigma) ** 2 - np.log(sigma * np.sqrt(2 * np.pi))
        else:
            raise ValueError(f"Unknown prior distribution: {dist}")
    return lp


def _ln_likelihood(fit_vals, fit_names, fixed, data, f_rep, sigma):
    """Log of likelihood P(data | params), Gaussian noise with std *sigma*."""
    profile = getattr(data, "beam_profile", "gaussian")
    sg_p = getattr(data, "super_gaussian_p", 2.0)
    resid = _residuals(fit_vals, fit_names, fixed,
                       data.scalar_rows, data.profiles, f_rep, profile, sg_p)
    n = len(resid)
    return -0.5 * np.sum(resid ** 2) / sigma ** 2 - n * np.log(sigma * np.sqrt(2 * np.pi))


def _ln_posterior(fit_vals, fit_names, fixed, data, f_rep, sigma, priors):
    """Log of posterior = log-prior + log-likelihood."""
    lp = _ln_prior(fit_vals, fit_names, priors)
    if not np.isfinite(lp):
        return -np.inf
    return lp + _ln_likelihood(fit_vals, fit_names, fixed, data, f_rep, sigma)


def run_mcmc(data: MeasurementData, f_rep_Hz: float,
             w0_fixed: float | None = None,
             sigma: float | None = None):
    """
    Run MCMC (emcee) to sample the posterior.

    Parameters
    ----------
    data : MeasurementData
    f_rep_Hz : float
    w0_fixed : float, optional
    sigma : float, optional
        Noise standard deviation. If None, estimated from a preliminary
        least-squares fit (the RMS residual).

    Returns
    -------
    dict with keys: fit_params, fixed, sampler, chain, flat_chain,
                    lnprob, percentiles, n_data, sigma, acceptance
    """
    fit_names = list(data.fit_params)
    fixed = {}
    for p in _ALL_PARAMS:
        if p not in fit_names:
            val = None
            attr = f"{p.replace('_um', '').replace('_Hz', '')}_guess"
            if hasattr(data, attr):
                val = getattr(data, attr)
            if val is None and hasattr(data, p):
                val = getattr(data, p)
            if val is None:
                val = {"w0_um": 1.0, "Fth1": 1.0, "delta": 0.2, "xi": 0.8}.get(p, 1.0)
            fixed[p] = val

    if w0_fixed is not None:
        fixed["w0_um"] = w0_fixed

    # Starting point from least-squares (fast)
    result = run_fit(data, f_rep_Hz, w0_fixed=w0_fixed)

    if sigma is None:
        resid = result["y_obs"] - result["y_pred"]
        sigma = np.sqrt(np.mean(resid ** 2)) + 1e-8

    # Collect priors (stored as attributes on data)
    priors = {}
    for name in fit_names:
        attr = f"prior_{name}"
        priors[attr] = getattr(data, attr, {"dist": "Uniform", "low": 0.0, "high": 10.0})

    n_dim = len(fit_names)
    p0_lsq = result["popt"]

    # Initialise walkers in a small ball around the LSQ result
    ndim = len(fit_names)
    nwalkers = data.n_walkers
    p0 = np.array([p0_lsq * (1.0 + 0.01 * np.random.randn(ndim)) for _ in range(nwalkers)])
    # Ensure all walkers have finite posterior
    for i in range(nwalkers):
        lp = _ln_prior(p0[i], fit_names, priors)
        while not np.isfinite(lp):
            p0[i] = p0_lsq * (1.0 + 0.01 * np.random.randn(ndim))
            lp = _ln_prior(p0[i], fit_names, priors)

    sampler = emcee.EnsembleSampler(
        nwalkers, ndim, _ln_posterior,
        args=(fit_names, fixed, data, f_rep_Hz, sigma, priors),
    )

    # Burn-in
    p0, _, _ = sampler.run_mcmc(p0, data.n_burn, progress=False)
    sampler.reset()

    # Production
    sampler.run_mcmc(p0, data.n_steps, progress=False)

    chain = sampler.get_chain()
    flat_chain = sampler.get_chain(discard=0, flat=True)
    lnprob = sampler.get_log_prob(discard=0, flat=True)

    percentiles = {}
    for i, name in enumerate(fit_names):
        vals = flat_chain[:, i]
        median = np.median(vals)
        lo, hi = np.percentile(vals, [16, 84])
        percentiles[name] = {"median": median, "lo": lo, "hi": hi, "mad": np.median(np.abs(vals - median))}

    return {
        "fit_params": fit_names,
        "fixed": fixed,
        "f_rep_Hz": f_rep_Hz,
        "beam_profile": getattr(data, "beam_profile", "gaussian"),
        "super_gaussian_p": getattr(data, "super_gaussian_p", 2.0),
        "sampler": sampler,
        "chain": chain,
        "flat_chain": flat_chain,
        "lnprob": lnprob,
        "percentiles": percentiles,
        "n_data": result["n_data"],
        "sigma": sigma,
        "acceptance": np.mean(sampler.acceptance_fraction),
    }


def print_mcmc_result(result: dict):
    """Pretty-print the MCMC posterior summary."""
    if "error" in result:
        print(f"  MCMC failed: {result['error']}")
        return

    print("\n" + "=" * 78)
    print("Bayesian MCMC result  (68% CI)")
    print("=" * 78)
    for name in result["fit_params"]:
        p = result["percentiles"][name]
        print(f"  {name:12s} = {p['median']:8.4f}  [{p['lo']:8.4f}, {p['hi']:8.4f}]  "
              f"(mad={p['mad']:.4f})")
    beam = result.get("beam_profile", "gaussian")
    print(f"  Beam profile:         {beam}", end="")
    if beam == "super_gaussian":
        print(f" (p={result['super_gaussian_p']:.1f})")
    else:
        print()
    print("  --- fixed ---")
    for name, val in result["fixed"].items():
        if name not in result["fit_params"]:
            print(f"  {name:12s} = {val:8.4f}  (fixed)")
    print(f"\n  Assumed noise sigma:  {result['sigma']:.4f}")
    print(f"  Data points:          {result['n_data']}")
    print(f"  Steps:                {result['chain'].shape[0]}")
    print(f"  Walkers:              {result['chain'].shape[1]}")
    print(f"  Acceptance fraction:  {result['acceptance']:.3f}")
