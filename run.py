#!/usr/bin/env python3
"""
Femtosecond-laser ablation model for BGO — CLI.

Modes
-----
  predict    Predict ablation depths and widths from config parameters.
  fit        Fit material parameters (Fth1, delta, xi) to measured data.

Usage
-----
  python run.py predict --help
  python run.py fit --help
"""

import argparse
import os
import numpy as np
import matplotlib.pyplot as plt

from src.material import Material
from src.laser import LaserConfig
from src.model import ablation_depth_per_pass, groove_width


# ====================================================================
# Shared config loader
# ====================================================================

def _load_configs(material_path, laser_path):
    mat = Material.from_toml(material_path)
    las = LaserConfig.from_toml(laser_path)
    return mat, las


# ====================================================================
# Predict mode
# ====================================================================

def register_predict(subparsers):
    p = subparsers.add_parser("predict", help="Predict ablation depths and widths")
    p.add_argument("--material", default="config/material.toml")
    p.add_argument("--laser", default="config/laser.toml")
    p.add_argument("--speeds", nargs="+", type=float, default=[1, 10, 100],
                   help="Scan speeds [um/s] for the table")
    p.add_argument("--energies", nargs="+", type=float, default=[2, 4.2, 8],
                   help="Pulse energies [uJ] for the plot")
    p.add_argument("--v-min", type=float, default=1,
                   help="Plot speed range min [um/s]")
    p.add_argument("--v-max", type=float, default=1000,
                   help="Plot speed range max [um/s]")
    p.add_argument("--params", nargs=3, type=float,
                   default=[1.0, 0.2, 0.8],
                   metavar=("Fth1", "delta", "xi"),
                   help="Material parameters for prediction")
    p.add_argument("--output", default="output/ablation_rate_plots.png",
                   help="Plot save path")
    p.set_defaults(func=cmd_predict)


def cmd_predict(args):
    mat, las = _load_configs(args.material, args.laser)

    Fth1, delta, xi = args.params

    print("=" * 78)
    print(f"Material: {mat.name} ({mat.formula})")
    print(f"Laser:    {las.wavelength_nm:.0f} nm, "
          f"{las.pulse_energy_J*1e6:.2f} uJ, "
          f"{las.repetition_rate_Hz/1e3:.1f} kHz, "
          f"w0 = {las.beam_waist_um:.1f} um")
    bprof = las.beam_profile
    if bprof == "super_gaussian":
        bprof += f" (p={las.super_gaussian_p:.0f})"
    print(f"Beam:     {bprof}")
    print(f"Params:   Fth1={Fth1}, delta={delta}, xi={xi}")
    print("=" * 78)

    # --- Multiphoton info ---
    nc, hv = mat.multiphoton_order(las.wavelength_nm)
    na, _  = mat.multiphoton_order(las.wavelength_nm, mat.bandgap_amorphous_eV)
    print(f"\nPhoton energy:        {hv:.3f} eV")
    print(f"Multiphoton order:     {nc}-ph (xtal) / {na}-ph (amorph)")
    print(f"Thermal diffusivity:  {mat.thermal_diffusivity_cm2_s:.4f} cm^2/s")

    # --- Table ---
    print("\n" + "=" * 78)
    print("Ablation depth per pass vs. scan speed")
    print("=" * 78)
    for v in args.speeds:
        d, N, F0, FthN = ablation_depth_per_pass(
            las.pulse_energy_J, las.beam_waist_um, las.repetition_rate_Hz,
            v, Fth1, delta, xi,
            las.beam_profile, las.super_gaussian_p,
        )
        w = groove_width(
            las.pulse_energy_J, las.beam_waist_um, las.repetition_rate_Hz,
            v, Fth1, delta, xi,
            las.beam_profile, las.super_gaussian_p,
        )
        print(f"v={v:>7.1f} um/s | N={N:9.1f} pulses | "
              f"F0={F0:6.2f} J/cm^2 | "
              f"Fth(N)={FthN:.3f} J/cm^2 | depth={d:.3f} um | "
              f"width={w:.1f} um")

    # --- Plots ---
    v_range = np.logspace(np.log10(args.v_min), np.log10(args.v_max), 200)
    E_Joules = [e * 1e-6 for e in args.energies]

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    for E_ in E_Joules:
        depths = [
            ablation_depth_per_pass(E_, las.beam_waist_um,
                                     las.repetition_rate_Hz,
                                     v, Fth1, delta, xi,
                                     las.beam_profile, las.super_gaussian_p)[0]
            for v in v_range
        ]
        depths = np.array(depths)
        label = f"E = {E_*1e6:.1f} uJ"
        axes[0].plot(v_range, depths, label=label)
        axes[1].plot(v_range, depths * v_range, label=label)

    axes[0].set_xscale("log")
    axes[0].set_xlabel("Scan speed (um/s)")
    axes[0].set_ylabel("Ablation depth per pass (um)")
    axes[0].set_title("Depth per pass vs. scan speed")
    axes[0].legend()
    axes[0].grid(alpha=0.3)

    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel("Scan speed (um/s)")
    axes[1].set_ylabel("Depth x speed (um^2/s, volumetric proxy)")
    axes[1].set_title("Material removal rate proxy")
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    plt.tight_layout()
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    plt.savefig(args.output, dpi=150)
    print(f"\nSaved plot: {args.output}")


# ====================================================================
# Fit mode
# ====================================================================

def register_fit(subparsers):
    p = subparsers.add_parser("fit", help="Fit material params to measurements")
    p.add_argument("--laser", default="config/laser.toml",
                   help="Laser config (for f_rep if not in data file)")
    p.add_argument("--data", default="config/measurements.toml",
                   help="Measurement data TOML file")
    p.add_argument("--w0", type=float, default=None,
                   help="Fix beam waist [um] (overrides data file and laser)")
    p.add_argument("--method", choices=["lsq", "bayes"], default="lsq",
                   help="Fit method: lsq = least-squares, bayes = MCMC")
    p.add_argument("--output", default=None,
                   help="Diagnostic plot save path (optional)")
    p.set_defaults(func=cmd_fit)


def cmd_fit(args):
    from src.fit import (load_measurements, run_fit, print_result,
                         run_mcmc, print_mcmc_result)

    data = load_measurements(args.data)

    # Determine f_rep: data file > laser config > default
    if data.f_rep_Hz is not None:
        f_rep = data.f_rep_Hz
    else:
        las = LaserConfig.from_toml(args.laser)
        f_rep = las.repetition_rate_Hz

    # Determine w0: --w0 flag > data file > laser config
    w0 = args.w0
    if w0 is None:
        w0 = data.w0_um
    if w0 is None:
        las = LaserConfig.from_toml(args.laser)
        w0 = las.beam_waist_um

    n_scalar = len(data.scalar_rows)
    n_profile = len(data.profiles)
    print(f"Data:         {args.data}")
    print(f"f_rep:        {f_rep:.0f} Hz")
    print(f"w0:           {w0:.2f} um (fixed)")
    print(f"Fit params:   {data.fit_params}")
    print(f"Method:       {args.method}")
    print(f"Beam profile: {data.beam_profile}", end="")
    if data.beam_profile == "super_gaussian":
        print(f" (p={data.super_gaussian_p})")
    else:
        print()
    print(f"Scalar rows:  {n_scalar}")
    print(f"1-D profiles: {n_profile}")

    if args.method == "bayes":
        result = run_mcmc(data, f_rep, w0_fixed=w0)
        print_mcmc_result(result)
        if args.output:
            _plot_bayes_diagnostic(result, args.output)
    else:
        result = run_fit(data, f_rep, w0_fixed=w0)
        print_result(result)
        if args.output:
            _plot_lsq_diagnostic(data, result, args.output)


def _plot_lsq_diagnostic(data, result, path):
    if "error" in result:
        return
    y_obs, y_pred = result["y_obs"], result["y_pred"]
    from src.fit import ScalarRow, ProfileRow
    from src.model import profile_1d

    # Reconstruct params from result
    params = result["fixed"].copy()
    params.update(zip(result["fit_params"], result["popt"]))
    profile = result.get("beam_profile", "gaussian")
    sg_p = result.get("super_gaussian_p", 2.0)

    n_plots = 1 + len(data.profiles)
    fig, axes = plt.subplots(1, n_plots, figsize=(5 * n_plots, 4))
    if n_plots == 1:
        axes = [axes]

    # --- Predicted vs observed scatter ---
    ax = axes[0]
    lo = min(y_obs.min(), y_pred.min())
    hi = max(y_obs.max(), y_pred.max())
    ax.plot([lo, hi], [lo, hi], "k--", alpha=0.3)
    ax.scatter(y_obs, y_pred, s=20)
    ax.set_xlabel("Observed")
    ax.set_ylabel("Predicted")
    ax.set_title("Predicted vs observed")
    ax.grid(alpha=0.3)
    ax.axis("equal")

    # --- One profile panel per measured profile ---
    for idx, prof in enumerate(data.profiles):
        ax = axes[1 + idx] if len(axes) > 1 + idx else axes[-1]
        E_J = prof.E_uJ * 1e-6
        pred = profile_1d(prof.y_um, E_J, params["w0_um"],
                          result["f_rep_Hz"], prof.v_um_s,
                          params["Fth1"], params["delta"], params["xi"],
                          profile, sg_p)
        ax.plot(prof.y_um, prof.depth_um, "o", label="observed", ms=4)
        ax.plot(prof.y_um, pred, "-", label="fitted")
        ax.set_xlabel("y (um)")
        ax.set_ylabel("Depth (um)")
        ax.set_title(f"Profile: v={prof.v_um_s} um/s, E={prof.E_uJ} uJ")
        ax.legend()
        ax.grid(alpha=0.3)

    plt.tight_layout()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    plt.savefig(path, dpi=150)
    print(f"Diagnostic plot: {path}")


def _plot_bayes_diagnostic(result, path):
    """Corner plot + trace plot from MCMC chain."""
    import corner

    fit_names = result["fit_params"]
    flat = result["flat_chain"]
    chain = result["chain"]
    percs = result["percentiles"]

    fig, axes = plt.subplots(2, 1, figsize=(10, 3 * len(fit_names) + 4))

    # --- Trace plot ---
    ax = axes[0]
    n_steps, n_walkers, n_dim = chain.shape
    for i in range(min(n_walkers, 8)):
        ax.plot(chain[:, i, 0], alpha=0.4, lw=0.5)
    ax.set_ylabel(fit_names[0])
    ax.set_title("Trace plot (first parameter, up to 8 walkers)")

    # --- Corner plot ---
    labels = [f"{n}\n[{p['lo']:.3f}, {p['hi']:.3f}]"
              for n, p in zip(fit_names, [percs[n] for n in fit_names])]
    fig2 = corner.corner(flat, labels=labels, truths=[percs[n]["median"] for n in fit_names],
                         quantiles=[0.16, 0.5, 0.84], show_titles=True,
                         fig=plt.figure(figsize=(8, 8)))
    fig2.tight_layout()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    fig2.savefig(path, dpi=150)
    plt.close(fig2)
    print(f"Bayesian diagnostic plot: {path}")


# ====================================================================
# Entry point
# ====================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Femtosecond-laser ablation model for BGO"
    )
    subparsers = parser.add_subparsers(dest="mode", required=True,
                                       help="Mode: predict or fit")

    register_predict(subparsers)
    register_fit(subparsers)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
