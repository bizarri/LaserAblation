#!/bin/bash
# ──────────────────────────────────────────────────────────────
# Run the BGO DFT workflow (pristine + O-vacancy)
#
# Prerequisites:
#   1. Install Quantum ESPRESSO (pw.x in PATH)
#   2. Download pseudopotentials from SSSP:
#      https://www.materialscloud.org/discover/sssp/
#      Place in ./pseudos/:
#        Bi.pbe-dn-kjpaw_psl.1.0.0.UPF
#        Ge.pbe-n-kjpaw_psl.1.0.0.UPF
#        O.pbe-n-kjpaw_psl.1.0.0.UPF
#   3. pip install numpy matplotlib
#
# Usage:
#   cd dft/
#   python generate_inputs.py --vacancy   # create all input files
#   bash run_all.sh
#   python plot_dielectric.py out/bgo.eps out/bgo_vo.eps \
#       --labels pristine vacancy -o dielectric_comparison.png
# ──────────────────────────────────────────────────────────────
set -euo pipefail

mkdir -p out

NPROC=${NPROC:-4}   # adjust to your machine

echo "=== Step 1: SCF pristine ==="
mpirun -np $NPROC pw.x < inputs/bgo_scf.in > out/bgo_scf.out

echo "=== Step 2: NSCF + optics pristine ==="
mpirun -np $NPROC pw.x < inputs/bgo_nscf.in > out/bgo_nscf.out

echo "=== Step 3: SCF vacancy ==="
mpirun -np $NPROC pw.x < inputs/bgo_vo_scf.in > out/bgo_vo_scf.out

echo "=== Step 4: NSCF + optics vacancy ==="
mpirun -np $NPROC pw.x < inputs/bgo_vo_nscf.in > out/bgo_vo_nscf.out

echo "=== Done ==="
echo "Plot with:"
echo "  python plot_dielectric.py out/bgo.eps out/bgo_vo.eps \\"
echo "      --labels pristine vacancy -o dielectric_comparison.png"
