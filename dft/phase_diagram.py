"""
Generate QE inputs for candidate Bi–Ge–O phases to identify the
black deposit by comparing computed optical absorption.

Phases:
  - Bi (rhombohedral, R-3m)
  - α-Bi₂O₃ (monoclinic, P21/c)
  - β-Bi₂O₃ (tetragonal, P-421c)
  - γ-Bi₂O₃ (bcc, I-43m)
  - δ-Bi₂O₃ (fcc, Fm-3m)
  - Bi₁₂GeO₂₀ (sillenite, I23)
  - Bi₄Ge₃O₁₂ (pristine BGO — reference)

For each phase this script writes a pw.x SCF + NSCF(optics) input
using published lattice parameters.

Usage:
  python phase_diagram.py
  python phase_diagram.py --phases Bi2O3_alpha Bi2O3_beta
"""
import argparse
from pathlib import Path

# ── Known structures (lattice params from ICSD / literature) ──

PHASES = {
    "Bi": {
        "space_group": "R-3m (166)",
        "a": 4.546, "c": 11.862,  # rhombohedral, hexagonal setting
        "ibrav": 5,               # trigonal R, rhombohedral axis
        "nat": 2,
        "ntyp": 1,
        "coords": [("Bi", 0.0, 0.0, 0.0),
                   ("Bi", 0.0, 0.0, 0.5)],
        "note": "Metallic Bi — check for Drude edge in ε₂",
    },
    "Bi2O3_alpha": {
        "space_group": "P21/c (14)",
        "a": 5.848, "b": 8.166, "c": 7.509, "beta": 112.98,
        "ibrav": -12,             # monoclinic P unique axis c
        "nat": 5,                 # Bi₄O₆ / 2 = 5 atoms in asymmetric unit
        "ntyp": 2,
        "coords": [
            ("Bi", 0.524, 0.184, 0.362),
            ("Bi", 0.208, 0.043, 0.160),
            ("O",  0.778, 0.308, 0.297),
            ("O",  0.013, 0.325, 0.019),
            ("O",  0.259, 0.106, 0.478),
        ],
        "note": "α-Bi₂O₃, monoclinic, stable RT phase",
    },
    "Bi2O3_beta": {
        "space_group": "P-421c (114)",
        "a": 7.738, "c": 5.731,
        "ibrav": 6,               # tetragonal P
        "nat": 10,                # 4 f.u. → Bi₈O₁₂
        "ntyp": 2,
        "coords": [
            ("Bi", 0.260, 0.260, 0.236),
            ("Bi", 0.260, 0.740, 0.764),
            ("Bi", 0.740, 0.260, 0.764),
            ("Bi", 0.740, 0.740, 0.236),
            ("O",  0.0,   0.0,   0.5),
            ("O",  0.5,   0.5,   0.0),
            ("O",  0.210, 0.462, 0.267),
            ("O",  0.462, 0.210, 0.267),
            ("O",  0.538, 0.790, 0.733),
            ("O",  0.790, 0.538, 0.733),
        ],
        "note": "β-Bi₂O₃, tetragonal, common laser-oxidation product",
    },
    "Bi2O3_gamma": {
        "space_group": "I-43m (217)",
        "a": 10.268,
        "ibrav": 3,               # cubic I
        "nat": 10,                # Bi₁₂O₁₆? Actually γ-Bi₂O₃ is Bi₁₂O₂₀ (bcc)
        "ntyp": 2,
        "coords": [  # simplified — user should get CIF
            ("Bi", 0.175, 0.175, 0.175),
            ("Bi", 0.325, 0.325, 0.325),
            ("O",  0.0,   0.0,   0.0),
            ("O",  0.5,   0.0,   0.0),
        ],
        "note": "γ-Bi₂O₃ (bcc, Bi₁₂O₂₀) — approximate, ICSD recommended",
    },
    "Bi2O3_delta": {
        "space_group": "Fm-3m (225)",
        "a": 5.66,
        "ibrav": 2,               # cubic F
        "nat": 3,
        "ntyp": 2,
        "coords": [
            ("Bi", 0.0, 0.0, 0.0),
            ("O",  0.25, 0.25, 0.25),
            ("O",  0.25, 0.25, 0.75),
        ],
        "note": "δ-Bi₂O₃, fluorite structure, single broad Raman peak ~630 cm⁻¹",
    },
    "Bi12GeO20": {
        "space_group": "I23 (197)",
        "a": 10.145,
        "ibrav": 3,               # cubic I
        "nat": 33,                # Bi₁₂GeO₂₀ → 33 atoms / primitive
        "ntyp": 3,
        "coords": [  # simplified — user should use CIF from ICSD
            ("Bi", 0.176, 0.318, 0.017),
            ("Ge", 0.0,   0.0,   0.0),
            ("O",  0.136, 0.260, 0.480),
        ],
        "note": "Sillenite — diagnostic Raman peak ~270 cm⁻¹",
    },
}


def write_phase_input(phase_name, data, pseudo_dir="./pseudos"):
    """Write SCF + NSCF(optics) pw.x inputs for a given phase."""
    label = phase_name.lower().replace("-", "_")
    outdir = Path("inputs") / "phases"
    outdir.mkdir(parents=True, exist_ok=True)

    # Downloaded from SSSP 1.2.1 PBE efficiency (materialscloud archive)
    pp = {"Bi": "Bi_pbe_v1.uspp.F.UPF",
          "Ge": "ge_pbe_v1.4.uspp.F.UPF",
          "O":  "O.pbe-n-kjpaw_psl.0.1.UPF"}

    species = sorted(set(a for a, *_ in data["coords"]))

    celldm = data.get("celldm", None)
    ibrav = data["ibrav"]
    nat = data["nat"]
    ntyp = len(species)

    # Build SYSTEM block
    sys_lines = [
        f"  ibrav = {ibrav},",
        f"  nat = {nat},",
        f"  ntyp = {ntyp},",
        "  ecutwfc = 60,",
        "  ecutrho = 480,",
        "  nbnd = 80,",
        "  occupations = 'smearing',",
        "  smearing = 'gaussian',",
        "  degauss = 0.01,",
    ]

    celldm_str = ""
    if ibrav < 0:
        # monoclinic etc
        a = data["a"]
        sys_lines.insert(0, f"  A = {a},")
        celldm_str = f"CELL_PARAMETERS (angstrom)\n 1.0 0.0 0.0\n 0.0 1.0 0.0\n 0.0 0.0 1.0"
    else:
        # Celldm(1) = a in bohr
        a_bohr = data["a"] / 0.529177
        sys_lines.insert(0, f"  celldm(1) = {a_bohr:.6f},")

    if "c" in data:
        c_over_a = data["c"] / data["a"]
        sys_lines.append(f"  celldm(3) = {c_over_a:.6f},")

    if "beta" in data:
        import math
        cos_beta = math.cos(math.radians(data["beta"]))
        sys_lines.append(f"  celldm(4) = {cos_beta:.6f},")

    # Assemble input
    lines = [
        "&CONTROL",
        f"  calculation = 'scf'",
        f"  prefix = '{label}'",
        f"  pseudo_dir = '{pseudo_dir}'",
        "  outdir = './out/'",
        "  verbosity = 'high'",
        "/",
        "&SYSTEM",
    ] + sys_lines + [
        "/",
        "&ELECTRONS",
        "  conv_thr = 1e-8",
        "  mixing_beta = 0.3",
        "/",
    ]

    if ibrav == 0 or ibrav < 0:
        lines.append("CELL_PARAMETERS (angstrom)")
        if ibrav < 0:
            lines.append(f"  {data['a']} 0.0 0.0")
            lines.append(f"  0.0 {data['b']} 0.0")
            lines.append(f"  0.0 0.0 {data['c']}")
        else:
            lines.append(f"  {data['a']} 0.0 0.0")
            lines.append(f"  0.0 {data['a']} 0.0")
            lines.append(f"  0.0 0.0 {data['c']}")

    lines.append("ATOMIC_SPECIES")
    for sp in species:
        lines.append(f"  {sp}  {pp[sp]}")

    lines.append("ATOMIC_POSITIONS crystal")
    for atom, x, y, z in data["coords"]:
        lines.append(f"  {atom}  {x:.6f}  {y:.6f}  {z:.6f}")

    lines.extend([
        "K_POINTS automatic",
        "  4 4 4  0 0 0",
    ])

    path = outdir / f"{label}_scf.in"
    path.write_text("\n".join(lines) + "\n")

    # NSCF + optics version
    nscf = "\n".join(lines).replace(
        "calculation = 'scf'", "calculation = 'nscf'")
    nscf = nscf.replace(
        "&CONTROL", "&CONTROL\n  loptics = .true.")
    path2 = outdir / f"{label}_nscf.in"
    path2.write_text(nscf)

    print(f"  {path.name}, {path2.name}")
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phases", nargs="*", default=list(PHASES),
                    help="Phases to generate (default: all)")
    ap.add_argument("--list", action="store_true",
                    help="List available phases and exit")
    args = ap.parse_args()

    if args.list:
        for name, data in PHASES.items():
            print(f"  {name:20s}  {data['space_group']:15s}  {data['note']}")
        return

    for name in args.phases:
        if name not in PHASES:
            print(f"Unknown phase '{name}', skipping.")
            continue
        print(f"Generating {name} ...")
        write_phase_input(name, PHASES[name])

    print("\nDone. Run with:")
    print("  mpirun -np 4 pw.x < inputs/phases/<phase>_scf.in")
    print("  mpirun -np 4 pw.x < inputs/phases/<phase>_nscf.in")
    print("  python plot_dielectric.py out/<phase>.eps")


if __name__ == "__main__":
    main()
