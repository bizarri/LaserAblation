Femtosecond-laser ablation model for BGO
=========================================

Physics
-------
- Logarithmic single-pulse ablation (Liu 1982): `d = δ · ln(F / Fth)`
- Multi-pulse incubation (Jee, Becker & Walser 1988): `Fth(N) = Fth₁ · N^(ξ-1)`
- Pulse overlap for scanned lines: `N = f_rep · 2 w₀ / v`
- All material specificity in 3 parameters (Fth₁, δ, ξ)

Beam profiles
-------------
The same 3 material parameters are used for all profiles — only the
spatial fluence distribution changes.

| Profile | Formula | F₀ | Notes |
|---|---|---|---|
| `gaussian` | `F₀·exp(-2r²/w₀²)` | `2E/(πw₀²)` | TEM00, default |
| `tophat` | `F₀` for r ≤ w₀ | `E/(πw₀²)` | Flat-top / homogenised |
| `super_gaussian` | `F₀·exp(-2(r/w₀)ᵖ)` | general | p=2 → Gaussian, p→∞ → top-hat |

CLI reference
-------------

    predict     Predict depths / widths from parameters
    fit         Fit parameters to measurements

### predict

    python run.py predict
    python run.py predict --params 0.8 0.15 0.75
    python run.py predict --speeds 0.5 5 50 --energies 2 4.2 8

| Flag | Default | Description |
|---|---|---|
| `--material` | `config/material.toml` | Material config |
| `--laser` | `config/laser.toml` | Laser config (beam profile, w₀, E, f_rep) |
| `--params` | `1.0 0.2 0.8` | Fth₁ δ ξ |
| `--speeds` | `1 10 100` | Scan speeds for table [µm/s] |
| `--energies` | `2 4.2 8` | Pulse energies for plot [µJ] |
| `--v-min` / `--v-max` | `1` / `1000` | Plot speed range |
| `--output` | `output/ablation_rate_plots.png` | Plot save path |

### fit

    python run.py fit                           # least-squares (default)
    python run.py fit --method bayes            # Bayesian MCMC
    python run.py fit --method bayes --output diag.png

| Flag | Default | Description |
|---|---|---|
| `--data` | `config/measurements.toml` | Measurement data file |
| `--laser` | `config/laser.toml` | Laser config (fallback for f_rep, w₀) |
| `--w0` | from data / laser | Override beam waist [µm] |
| `--method` | `lsq` | `lsq` or `bayes` |
| `--output` | (none) | Diagnostic plot path |

What can be fitted vs fixed
---------------------------
Set `params` in the `[fit]` section of your data file:

    [fit]
    params = ["Fth1", "delta", "xi"]           # fit these 3
    params = ["Fth1", "delta", "xi", "w0_um"]  # fit w₀ too
    params = ["delta"]                          # fix Fth₁, ξ, w₀

Parameters NOT in the list are taken from `*_guess` fields in the file,
or from the laser config, or use built-in defaults.

The `super_gaussian_p` exponent can also be fitted:

    params = ["Fth1", "delta", "xi", "super_gaussian_p"]

Data types (can mix-and-match in one file)
------------------------------------------

    # Scalar width at a given speed + energy (one number)
    [[rows]]
    v_um_s = 10
    E_uJ   = 4.2
    width_um = 24          # groove full-width [µm]

    # Scalar depth (can be same row or separate)
    [[rows]]
    v_um_s = 10
    E_uJ   = 4.2
    depth_um = 0.5

    # Full 1-D profile d(y) perpendicular to scan direction
    [[profiles]]
    v_um_s = 2
    E_uJ   = 4.2
    data = [
      [-3.200, 0.000], [-2.286, 0.793], [0.000, 2.206],
      [2.286, 0.793], [3.200, 0.000],
    ]

Fit methods
-----------

| Method | Command | Output | When to use |
|---|---|---|---|
| LSQ | `--method lsq` | Point estimate ± std err | Fast, well-constrained data |
| Bayes | `--method bayes` | Posterior median + 68% CI + corner plot | Degenerate problems, weak data, top-hat beams |

Bayesian priors (optional, defaults sensible)
----------------------------------------------

    [priors]
      [priors.Fth1]
      dist = "LogNormal"        # also: Uniform, Normal
      mu = 0.0                  # ln(1.0)
      sigma = 1.5
      [priors.delta]
      dist = "LogNormal"
      mu = -1.6                 # ln(0.2)
      sigma = 1.5
      [priors.xi]
      dist = "Uniform"
      low = 0.5
      high = 1.0

Beam profile configuration
--------------------------
Set in `config/laser.toml` or per-measurement file:

    [beam]
    type = "super_gaussian"    # gaussian (default), tophat, super_gaussian
    exponent_p = 4             # only for super_gaussian

Profile affects fitting: a top-hat beam makes width constant (= 2w₀),
so Fth₁ and ξ become degenerate from speed-only data.  Use multiple
energies or the Bayesian method to break the degeneracy.

Project structure
-----------------

    config/
        material.toml       BGO constants (bandgap, density, thermal)
        laser.toml          Laser parameters + beam profile
        measurements.toml   Example synthetic data
    src/
        model.py            Physics (profile-independent, dispatches per beam)
        material.py         Material dataclass + TOML loader
        laser.py            LaserConfig dataclass + TOML loader
        fit.py              LSQ + Bayesian MCMC fitting
    run.py                  CLI entry point
    output/                 Generated plots
