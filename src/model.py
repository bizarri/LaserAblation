"""
Material-independent ablation physics for multiple beam profiles.

Supported beam profiles
-----------------------
  gaussian         F(r) = F0 * exp(-2 r² / w0²)           [TEM00, default]
  tophat           F(r) = F0                for r ≤ w0    [flat-top / homogenised]
  super_gaussian   F(r) = F0 * exp(-2 (r/w0)^p)           [interpolates, p ≥ 2]

All profile types share the same three material parameters Fth1, delta_um, xi.
The beam profile only changes the spatial fluence distribution.
"""

import numpy as np
from math import gamma


# ====================================================================
# Per-profile fluence normalisation
# ====================================================================

def peak_fluence_for_profile(E_J, w0_um, profile="gaussian", p=2.0):
    """
    Peak on-axis fluence F0 [J/cm²] for a given beam profile.

    For Gaussian and super-Gaussian:
        F0 = 2E / (π w0²)           (matches standard formula for p=2)
    For top-hat:
        F0 = E / (π w0²)            (uniform across the beam)
    """
    w0_cm = w0_um * 1e-4
    if profile == "tophat":
        return E_J / (np.pi * w0_cm ** 2)
    elif profile == "super_gaussian" and p != 2.0:
        return E_J * p / (np.pi * w0_cm ** 2 * 2.0 ** (1.0 - 2.0 / p)
                          * gamma(2.0 / p))
    else:
        return 2.0 * E_J / (np.pi * w0_cm ** 2)


def _f(t, profile, p):
    """Normalised radial fluence profile: F(r) = F0 * f(r/w0)."""
    if profile == "gaussian":
        return np.exp(-2.0 * t ** 2)
    elif profile == "tophat":
        return np.where(t <= 1.0, 1.0, 0.0)
    elif profile == "super_gaussian":
        return np.exp(-2.0 * t ** p)
    else:
        raise ValueError(f"Unknown beam profile: {profile}")


def _inverse_f(u, w0_um, profile, p):
    """
    Radial coordinate where the normalised fluence equals *u*
    (0 < u ≤ 1).  Returns 0 when u > 1 (below threshold everywhere).
    """
    if u >= 1.0:
        return 0.0
    if profile == "gaussian":
        return w0_um * np.sqrt(-0.5 * np.log(u))
    elif profile == "tophat":
        return w0_um if u > 0.0 else 0.0
    elif profile == "super_gaussian":
        return w0_um * (-0.5 * np.log(u)) ** (1.0 / p)
    else:
        raise ValueError(f"Unknown beam profile: {profile}")


# ====================================================================
# Shared helpers (profile-independent physics)
# ====================================================================

def n_pulses_overlap(f_rep_Hz, w0_um, v_um_s):
    """
    Number of pulses that overlap at a given point: N = f_rep * 2 w0 / v.
    """
    return f_rep_Hz * (2.0 * w0_um) / v_um_s


def threshold_with_incubation(Fth1, N, xi):
    """Fth(N) = Fth1 * N^(xi-1)."""
    return Fth1 * np.power(np.maximum(N, 1.0), xi - 1.0)


def _accum_ratio(E_J, w0_um, f_rep_Hz, v_um_s, Fth1, xi,
                  profile="gaussian", p=2.0):
    """Peak accumulated-fluence / threshold ratio (at y=0)."""
    F0 = peak_fluence_for_profile(E_J, w0_um, profile, p)
    N = n_pulses_overlap(f_rep_Hz, w0_um, v_um_s)
    Fth_N = threshold_with_incubation(Fth1, N, xi)
    return N * F0 / Fth_N, F0, N, Fth_N


# ====================================================================
# Main physics quantities
# ====================================================================

def ablation_depth_per_pass(E_J, w0_um, f_rep_Hz, v_um_s, Fth1, delta_um, xi,
                             profile="gaussian", p=2.0):
    """
    Peak ablation depth at the centre of the groove [um].

    This depends only on y=0, so it is *independent* of the beam profile.
    """
    ratio, F0, N, Fth_N = _accum_ratio(E_J, w0_um, f_rep_Hz, v_um_s,
                                        Fth1, xi, profile, p)
    depth = delta_um * np.log(ratio) if ratio > 1.0 else 0.0
    return depth, N, F0, Fth_N


def groove_width(E_J, w0_um, f_rep_Hz, v_um_s, Fth1, delta_um, xi,
                  profile="gaussian", p=2.0):
    """
    Full width of the ablated line [um] perpendicular to scan.

    The width depends on *where* the fluence drops below threshold,
    which is profile-dependent.
    """
    ratio, *_ = _accum_ratio(E_J, w0_um, f_rep_Hz, v_um_s, Fth1, xi, profile, p)
    if ratio <= 1.0:
        return 0.0
    return 2.0 * _inverse_f(1.0 / ratio, w0_um, profile, p)


def profile_1d(y_um, E_J, w0_um, f_rep_Hz, v_um_s, Fth1, delta_um, xi,
               profile="gaussian", p=2.0):
    """
    Full 1-D depth profile d(y) perpendicular to the scan direction.

    For a general beam profile with normalised fluence f(t):

        d(y) = delta * ln(N * F0 / Fth(N) * f(|y|/w0))
             = delta * (ln(ratio) + ln(f(|y|/w0)))

    Non-positive values are clipped to 0 (no ablation).
    """
    y_um = np.asarray(y_um, dtype=float)
    ratio, *_ = _accum_ratio(E_J, w0_um, f_rep_Hz, v_um_s, Fth1, xi, profile, p)
    if ratio <= 1.0:
        return np.zeros_like(y_um)
    t = np.abs(y_um) / w0_um
    f_val = _f(t, profile, p)
    depths = delta_um * (np.log(ratio) + np.log(np.maximum(f_val, 1e-300)))
    y_edge = _inverse_f(1.0 / ratio, w0_um, profile, p)
    depths[np.abs(y_um) >= y_edge] = 0.0
    return np.maximum(depths, 0.0)
