"""
Generate Quantum ESPRESSO input files for pristine and O-vacancy BGO.

Crystal structure:  Bi₄Ge₃O₁₂, cubic I-43d (#220), a = 10.5193 Å
  Bi 16c (0.33753, 0.33753, 0.33753)
  Ge 12a (0.50000, 0.25000, 0.62500)
  O  48e (0.37650, 0.31950, 0.53770)

Uses ASE for robust space-group expansion.

Requirements:
  pip install ase

Usage:
  python generate_inputs.py                        # pristine only
  python generate_inputs.py --vacancy               # pristine + 2×1×1 vacancy
  python generate_inputs.py --vacancy --supercell 2 2 2   # 2×2×2 supercell
  python generate_inputs.py --list                  # print structure
"""
import argparse
from pathlib import Path

import numpy as np
from ase.spacegroup import crystal


A = 10.5193  # lattice constant [Å]

# Downloaded from SSSP 1.2.1 PBE efficiency (materialscloud archive)
PSEUDOPOTENTIALS = {
    "Bi": "Bi_pbe_v1.uspp.F.UPF",
    "Ge": "ge_pbe_v1.4.uspp.F.UPF",
    "O":  "O.pbe-n-kjpaw_psl.0.1.UPF",
}


def build_bgo():
    """Return ASE Atoms for the BGO conventional cell (76 atoms)."""
    return crystal(
        symbols=["Bi", "Ge", "O"],
        basis=[
            (0.33753, 0.33753, 0.33753),   # Bi 16c
            (0.50000, 0.25000, 0.62500),   # Ge 12a
            (0.37650, 0.31950, 0.53770),   # O  48e
        ],
        spacegroup=220,
        cellpar=[A, A, A, 90, 90, 90],
        primitive_cell=False,
    )


def write_qe_input(atoms, path, prefix, calc_type, nbnd, kpts,
                   ecutwfc=60, ecutrho=480, pseudo_dir="./pseudos"):
    """Write a plain-text pw.x input file."""
    lines = []
    lines.append(f"&CONTROL")
    lines.append(f"  calculation = '{calc_type}'")
    lines.append(f"  prefix = '{prefix}'")
    lines.append(f"  pseudo_dir = '{pseudo_dir}'")
    lines.append(f"  outdir = './out/'")
    lines.append(f"  tprnfor = .true.")
    lines.append(f"  tstress = .true.")
    lines.append(f"  verbosity = 'high'")
    lines.append(f"/")
    lines.append(f"&SYSTEM")
    lines.append(f"  ibrav = 0,")
    lines.append(f"  nat = {len(atoms)},")
    lines.append(f"  ntyp = 3,")
    lines.append(f"  ecutwfc = {ecutwfc},")
    lines.append(f"  ecutrho = {ecutrho},")
    lines.append(f"  nbnd = {nbnd},")
    lines.append(f"  occupations = 'smearing',")
    lines.append(f"  smearing = 'gaussian',")
    lines.append(f"  degauss = 0.01,")
    lines.append(f"/")
    lines.append(f"&ELECTRONS")
    lines.append(f"  conv_thr = 1e-8")
    lines.append(f"  mixing_beta = 0.3")
    lines.append(f"/")
    if calc_type == "nscf":
        lines.append(f"&INPUTPP")
        lines.append(f"  loptics = .true.")
        lines.append(f"/")
    lines.append(f"CELL_PARAMETERS (angstrom)")
    cell = atoms.cell
    for i in range(3):
        lines.append(f"  {cell[i,0]:.6f}  {cell[i,1]:.6f}  {cell[i,2]:.6f}")
    lines.append(f"ATOMIC_SPECIES")
    for sp in ["Bi", "Ge", "O"]:
        lines.append(f"  {sp}  {PSEUDOPOTENTIALS[sp]}")
    lines.append(f"ATOMIC_POSITIONS crystal")
    for atom in atoms:
        frac = atom.scaled_position
        lines.append(f"  {atom.symbol}  {frac[0]:.8f}  {frac[1]:.8f}  {frac[2]:.8f}")
    lines.append(f"K_POINTS automatic")
    lines.append(f"  {kpts[0]} {kpts[1]} {kpts[2]}  0 0 0")
    content = "\n".join(lines) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    return path


def main():
    ap = argparse.ArgumentParser(description="Generate QE inputs for BGO")
    ap.add_argument("--vacancy", action="store_true")
    ap.add_argument("--supercell", nargs=3, type=int, default=[2, 1, 1])
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()

    pristine = build_bgo()
    print(f"Pristine BGO: {len(pristine)} atoms, "
          f"{pristine.get_chemical_formula()}")

    if args.list:
        print(f"  Cell (Å):\n{pristine.cell}")
        print(f"  Fractional positions:")
        for atom in pristine:
            f = atom.scaled_position
            print(f"    {atom.symbol:2s}  {f[0]:.8f}  {f[1]:.8f}  {f[2]:.8f}")
        return

    outdir = Path("inputs")
    write_qe_input(pristine, outdir / "bgo_scf.in",
                   prefix="bgo", calc_type="scf",
                   nbnd=120, kpts=(4, 4, 4))
    print("  wrote inputs/bgo_scf.in")

    write_qe_input(pristine, outdir / "bgo_nscf.in",
                   prefix="bgo", calc_type="nscf",
                   nbnd=200, kpts=(6, 6, 6))
    print("  wrote inputs/bgo_nscf.in")

    if args.vacancy:
        nx, ny, nz = args.supercell
        sc = pristine * (nx, ny, nz)
        print(f"Supercell {nx}×{ny}×{nz}: {len(sc)} atoms")

        o_idx = next(i for i, a in enumerate(sc) if a.symbol == "O")
        vac = sc.copy()
        vac.pop(o_idx)
        print(f"  Removed O atom #{o_idx} (was at {sc[o_idx].position} Å)")
        print(f"  Vacancy cell: {len(vac)} atoms")

        # k-points: commensurate with pristine kpts
        k_scf = (max(4//nx, 1), max(4//ny, 1), max(4//nz, 1))
        k_nscf = (max(6//nx, 1), max(6//ny, 1), max(6//nz, 1))

        write_qe_input(vac, outdir / "bgo_vo_scf.in",
                       prefix="bgo_vo", calc_type="scf",
                       nbnd=200, kpts=k_scf)
        print("  wrote inputs/bgo_vo_scf.in")

        write_qe_input(vac, outdir / "bgo_vo_nscf.in",
                       prefix="bgo_vo", calc_type="nscf",
                       nbnd=200, kpts=k_nscf)
        print("  wrote inputs/bgo_vo_nscf.in")

    print("\nNext steps:")
    print("  1. Download pseudopotentials (SSSP library) into ./pseudos/:")
    print("     https://www.materialscloud.org/discover/sssp/")
    for sp, pp in PSEUDOPOTENTIALS.items():
        print(f"     - {pp}")
    print("  2. Run: mpirun -np 4 pw.x < inputs/bgo_scf.in > out/bgo_scf.out")
    print("  3. Run: mpirun -np 4 pw.x < inputs/bgo_nscf.in > out/bgo_nscf.out")
    print("  4. Plot: python plot_dielectric.py out/bgo.eps")


if __name__ == "__main__":
    main()
