Femtosecond-laser ablation model for BGO
=========================================

Physics
-------

### Material parameters

The ablation response is captured by three material parameters:

**Fth₁ [J/cm²] — single-pulse threshold fluence**
  Minimum fluence at which ablation begins for a single pulse.
  Related to the energy needed to heat, melt, and vaporise the
  material within the optical penetration depth.  A higher bandgap
  or stronger bonding → higher Fth₁.

**δ [µm] — penetration depth / absorption length**
  Exponential scale length of the ablation rate.  At fluences just
  above threshold, the depth per pulse is δ.  Physically δ ≈ 1/α,
  where α is the effective absorption coefficient at the laser
  wavelength — but under femtosecond excitation this can be much
  larger than the cold 1/α due to non-linear absorption and
  transient metallic layer formation.

**ξ — incubation exponent (dimensionless, 0 < ξ ≤ 1)**
  Governs how the threshold drops with repeated pulsing:
  the threshold after N pulses is Fth(N) = Fth₁ · N^(ξ-1).
  ξ = 1 means no incubation (threshold independent of N),
  ξ → 0 means strong incubation.  Physically ξ is related to
  the accumulation of laser-induced defects (colour centres,
  lattice disorder) that increase the absorptivity.

### Ablation equations

- Single-pulse depth (Liu 1982): `d = δ · ln(F / Fth₁)`
  Only valid for F > Fth₁; below threshold the depth is zero.

- Multi-pulse incubation (Jee, Becker & Walser 1988):
  `Fth(N) = Fth₁ · N^(ξ-1)`
  Repeated pulsing lowers the effective threshold.

- Pulse overlap for scanned lines:
  `N = f_rep · 2 w₀ / v`   (number of pulses hitting the same spot)
  where f_rep is the repetition rate, w₀ the 1/e² beam waist,
  and v the scan speed.

### Combined formula

  depth = δ · ln( N · F₀ / Fth(N) )   where F₀ = 2E/(πw₀²) for a Gaussian beam.

  Expanding:
  depth = δ · [ ln(2E/π) − ln(Fth₁) − ξ·ln(w₀) + (ξ−2)·ln(v) + ln(E) + ... ]

  This makes the sensitivity structure explicit:
  - δ scales everything linearly
  - Fth₁ only shifts the depth (ln(Fth₁) with a −δ coefficient)
  - ξ controls how speed and repetition rate affect the depth

The beam profile only changes the *spatial* fluence distribution
(affecting groove width), not the peak depth — all profiles share
the same three material parameters.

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

Design of experiments (DOE)
---------------------------

The model has 4 unknowns (Fth₁, δ, ξ, w₀) but peak depth is only
sensitive to 3 combinations.  A strategic set of ~6 trenches gives a
well-constrained fit.

### Sensitivity summary

| Derivative | = | What it tells you |
|---|---|---|
| ∂depth / ∂ln(E) | **δ** | Slope of depth vs ln(pulse energy) → δ directly |
| ∂depth / ∂ln(v) | **δ·(ξ−2)** | Speed slope → ξ once δ is known |
| ∂depth / ∂ln(Fth₁) | −δ | Fth₁ degenerate with δ from depth alone |
| ∂depth / ∂ln(w₀) | −δ·ξ | w₀ needs width data or independent measurement |

### Protocol

**Phase 0 — w₀ calibration** (optional but recommended)
  Measure the 1/e² beam waist with a camera or knife-edge at focus.
  If unavailable, w₀ can be fitted from width data.

**Phase 1 — δ from energy variation** (3 trenches)
  - Fix scan speed to ~10 µm/s (same as your single point).
  - Cut trenches at **≥3 pulse energies** spanning ~2× (e.g. 2, 4, 8 µJ).
  - Measure centre depth of each trench.
  - Plot depth vs ln(E): the slope is δ.

    Example:
        E = 2.0 µJ, depth = ___ µm
        E = 4.2 µJ, depth = ___ µm
        E = 8.0 µJ, depth = ___ µm
        → fit: depth = δ · ln(E) + const   →   δ ≈ (d₂ − d₁) / ln(E₂/E₁)

**Phase 2 — ξ from speed variation** (2–3 trenches)
  - Fix pulse energy to the mid value from Phase 1.
  - Cut trenches at **≥3 speeds** spanning ~1 decade (e.g. 5, 10, 50 µm/s).
  - Measure centre depth.
  - ξ = 2 + slope/δ, where slope = ∂depth / ∂ln(v).

**Phase 3 — w₀ cross-check** (1 width measurement)
  - At any condition, measure the groove full-width (edge to edge).
  - The width depends on w₀ and is largely independent of δ.
  - Alternatively, include a full depth profile [[profiles]] to fit w₀.

### Measurement matrix (minimal)

| # | v [µm/s] | E [µJ] | Measure | Constrains |
|---|---|---|---|---|
| 1 | 10 | 2 | depth | δ (with #2, #3) |
| 2 | 10 | 4.2 | depth, width | δ |
| 3 | 10 | 8 | depth | δ |
| 4 | 5 | 4.2 | depth | ξ (with #2, #5) |
| 5 | 50 | 4.2 | depth, width | ξ |
| 6 | (any) | (any) | full profile | w₀, beam shape |

A template with blanks is in `config/measurements.toml`.  Run the fit
after each phase to see how the posterior shrinks:

    python run.py fit --method bayes

Raman identification of post-ablation phases
---------------------------------------------

Fs-laser ablation of BGO leaves a black deposit in the groove whose
chemical origin can be identified by micro-Raman spectroscopy.  Below
is a reference table of the relevant phases, their diagnostic peaks,
and key literature.

### BGO and Bi–Ge–O phases

| Phase | Formula | Key Raman peaks [cm⁻¹] | Ref. |
|---|---|---|---|
| Bismuth germanate (eulytine) | **Bi₄Ge₃O₁₂** | strong cluster below 450, ~357(s), 471, 556, weak ~800 | [1,1a,2,3] |
| Sillenite | **Bi₁₂GeO₂₀** | ~270(s), 40–720 range (36 lines at 15 K) | [4,5] |

### Bismuth oxide polymorphs

| Phase | Crystal system | Key Raman peaks [cm⁻¹] | Ref. |
|---|---|---|---|
| **α-Bi₂O₃** | monoclinic (stable RT–730 °C) | rich spectrum below 600; see [6] for full list | [6,7] |
| **β-Bi₂O₃** | tetragonal (metastable) | **125, 314, 376, 460** | [7,8] |
| **γ-Bi₂O₃** | bcc (metastable) | **129, 271, 334, 532** | [7,9] |
| **δ-Bi₂O₃** | fcc (high-T, >730 °C) | **~630** broad (single T₂g mode) | [7,10] |

### Elemental bismuth

| Phase | Key Raman peaks [cm⁻¹] | Ref. |
|---|---|---|
| Rhombohedral **Bi** | **70 (E_g), 96 (A₁g)** + second-order ~185 | [8] |

### Quick diagnostic guide

| If your spectrum shows… | Likely assignment |
|---|---|
| Strong ~357 cm⁻¹ + cluster below 450 | **Pristine BGO** (unmodified substrate) |
| Strong ~270 cm⁻¹ (no ~357) | **Bi₁₂GeO₂₀ sillenite** — chemical decomposition, GeO₄ units rearranged |
| Broad ~630 cm⁻¹ alone | **δ-Bi₂O₃** or disordered [BiOₙ] units at grain boundaries [7,11] |
| ~314 + ~460 (no ~270, no ~357) | **β-Bi₂O₃** — common laser-induced oxide on Bi [8] |
| ~129 + ~334 + ~532 | **γ-Bi₂O₃** |
| ~70 + ~96 sharp | **Metallic Bi** nanoparticles or film |
| ~70 + ~96 + ~314 + ~460 | Coexisting **Bi + β-Bi₂O₃** (mixed region) |

### Practical measurement

- Excitation: 514 or 633 nm (avoid BGO photoluminescence if any)
- Range: 50–800 cm⁻¹ covers all diagnostic peaks
- Acquisition: 10–30 s, 1–5 mW (avoid laser-induced oxidation from the
  Raman probe itself)
- Map across the groove (centre → edge → unaffected substrate) to
  reveal the spatial distribution of different phases

### References

1. J.P. Coutures et al., "Infrared and Raman study of the optical
   phonons in Bi₄Ge₃O₁₂ single crystal", *Solid State Commun.* **17**,
   1035 (1976).
   DOI: [10.1016/0038-1098(76)90146-0](https://doi.org/10.1016/0038-1098(76)90146-0)

1a. B. Mihailova, D. Toncheva, M. Gospodinov, L. Konstantinov,
    "Raman spectroscopic study of Mn-doped Bi₄Ge₃O₁₂",
    *Solid State Commun.* **112**, 11 (1999).
    DOI: [10.1016/S0038-1098(99)00299-9](https://doi.org/10.1016/S0038-1098(99)00299-9)
    — reports peaks at 471 and 556 cm⁻¹ (O–Ge–O bending), 397 cm⁻¹
    (GeO₄ tetrahedra).

2. X. Zhang et al., "High temperature Raman spectra and micro-structure
   of Bi₄Ge₃O₁₂ crystal and its melt", *Acta Phys. Sin.* **56**, 1152 (2007).
   DOI: [10.7498/aps.56.1152](https://doi.org/10.7498/aps.56.1152)

3. P. Beneventi, D. Bersani, P.P. Lottici, L. Kovács, "A Raman study of
   Bi₄(GeₓSi₁₋ₓ)₃O₁₂ crystals", *Solid State Commun.* **93**, 143 (1995).
   DOI: [10.1016/0038-1098(94)00743-8](https://doi.org/10.1016/0038-1098(94)00743-8)

4. S. Venugopalan and A.K. Ramdas, "Raman Spectra of Bismuth Germanium
   Oxide and Bismuth Silicon Oxide", *Phys. Rev. B* **5**, 4065 (1972).
   DOI: [10.1103/PhysRevB.5.4065](https://doi.org/10.1103/PhysRevB.5.4065)

5. W. Wojdowski, "Vibrational Modes in Bi₁₂GeO₂₀ and Bi₁₂SiO₂₀ Crystals",
   *Phys. Status Solidi B* **130**, 121 (1985).
   DOI: [10.1002/pssb.2221300109](https://doi.org/10.1002/pssb.2221300109)

6. S.N. Narang, N.D. Patel, V.B. Kartha, "Infrared and Raman spectral
   studies and normal modes of α-Bi₂O₃", *J. Mol. Struct.* **327**, 221 (1994).
   DOI: [10.1016/0022-2860(94)08160-3](https://doi.org/10.1016/0022-2860(94)08160-3)

7. O. Depablos-Rivera, A. Martínez, S.E. Rodil, "Interpretation of the
   Raman spectra of bismuth oxide thin films presenting different
   crystallographic phases", *J. Alloys Compd.* **853**, 157245 (2021).
   DOI: [10.1016/j.jallcom.2020.157245](https://doi.org/10.1016/j.jallcom.2020.157245)

8. C. Díaz-Guerra, P. Almodóvar, M. Camacho-López, S. Camacho-López,
   J. Piqueras, "Formation of β-Bi₂O₃ and δ-Bi₂O₃ during laser
   irradiation of Bi films studied in-situ by spatially resolved Raman
   spectroscopy", *J. Alloys Compd.* **723**, 1137 (2017).
   DOI: [10.1016/j.jallcom.2017.06.263](https://doi.org/10.1016/j.jallcom.2017.06.263)

9. γ-Bi₂O₃ nanorods: 129, 271, 334, 532 cm⁻¹ — reported in
   *IJAERD* (2017) and *Orient J. Chem.* **32** (2016).

10. H.A. Harwig, "On the Structure of Bismuthsesquioxide: the α, β, γ,
    and δ-phase", *Z. Anorg. Allg. Chem.* **444**, 151 (1978).
    DOI: [10.1002/zaac.19784440118](https://doi.org/10.1002/zaac.19784440118)

11. Depablos-Rivera et al. note that the broad ~600 cm⁻¹ band can also
    arise from residual [BiOₙ] units at grain boundaries, not exclusively
    δ-Bi₂O₃ — see ref. [7] for discussion.

DFT validation (Quantum ESPRESSO)
----------------------------------

See `dft/README.md` for a complete workflow to test whether oxygen
vacancies in BGO create sub-gap optical absorption (black colour).

Two approaches are provided:

1. **O-vacancy supercell** — compute ε₂(ω) for pristine BGO vs a
   2×1×1 supercell with one O removed.  If sub-gap absorption appears
   in the visible range, oxygen deficiency explains the black colour.

2. **Candidate-phase absorption** — compute ε₂(ω) for Bi₂O₃
   polymorphs (α, β, γ, δ), Bi₁₂GeO₂₀, and metallic Bi directly.
   The phase(s) with strong visible absorption are the likely
   redeposit.

Generated with ASE from published crystal structures (Buneeva et al.
2015, CrystEngComm).  Requires Quantum ESPRESSO + pseudopotentials
from the SSSP library.

Project structure
-----------------

    config/
        material.toml       BGO constants (bandgap, density, thermal)
        laser.toml          Laser parameters + beam profile
        measurements.toml   DOE template + Bayesian priors
    src/
        model.py            Physics (profile-independent, dispatches per beam)
        material.py         Material dataclass + TOML loader
        laser.py            LaserConfig dataclass + TOML loader
        fit.py              LSQ + Bayesian MCMC fitting
    dft/
        generate_inputs.py  Generate QE inputs for BGO ± O vacancy
        phase_diagram.py    Generate QE inputs for candidate redeposit phases
        plot_dielectric.py  Plot ε₂(ω) from QE loptics output
        run_all.sh          Driver script
        pseudos/            Place SSSP pseudopotentials here
        inputs/             Generated QE input files
        out/                QE output goes here
        README.md           DFT workflow instructions
    run.py                  CLI entry point
    output/                 Generated plots
