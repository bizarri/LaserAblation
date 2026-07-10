# DFT validation: BGO oxygen vacancy → black colour

## Objective

Test whether an oxygen vacancy in BGO creates sub-gap optical
absorption that explains the black colour of the post-ablation deposit.

## Workflow

```
generate_inputs.py   →   inputs/bgo_scf.in     (pristine SCF)
                         inputs/bgo_nscf.in    (pristine NSCF + optics)
                         inputs/bgo_vo_scf.in  (O-vacancy SCF)
                         inputs/bgo_vo_nscf.in (O-vacancy NSCF + optics)

pw.x (SCF)           →   out/bgo.out, out/bgo_vo.out   (charge density)
pw.x (NSCF)          →   out/bgo.eps, out/bgo_vo.eps   (dielectric fn)

plot_dielectric.py   →   dielectric_comparison.png
```

## Requirements

```bash
pip install ase numpy matplotlib
```

## Pseudopotentials (SSSP library)

Download the **PBEsol efficiency** set from:
https://www.materialscloud.org/discover/sssp/table/pbe/efficiency

Direct download links (right-click → "Save link as…" → `pseudos/`):
- https://www.quantum-espresso.org/upf_files/Bi.pbe-dn-kjpaw_psl.1.0.0.UPF
- https://www.quantum-espresso.org/upf_files/Ge.pbe-n-kjpaw_psl.1.0.0.UPF
- https://www.quantum-espresso.org/upf_files/O.pbe-n-kjpaw_psl.1.0.0.UPF

These are SSSP pseudopotentials (the QE-recommended library), hosted
on the QE website for convenience.

## Run

```bash
cd dft/
python generate_inputs.py --vacancy
mpirun -np 4 pw.x < inputs/bgo_scf.in > out/bgo_scf.out
mpirun -np 4 pw.x < inputs/bgo_nscf.in > out/bgo_nscf.out
mpirun -np 4 pw.x < inputs/bgo_vo_scf.in > out/bgo_vo_scf.out
mpirun -np 4 pw.x < inputs/bgo_vo_nscf.in > out/bgo_vo_nscf.out
python plot_dielectric.py out/bgo.eps out/bgo_vo.eps \
    --labels pristine vacancy -o dielectric_comparison.png
```

## Expected result

- **Pristine BGO**: no absorption below the band gap (~3.4 eV with PBE,
  4.6–4.7 eV experimental). ε₂ is zero in the visible range (1.6–3.2 eV).
- **O-vacancy BGO**: a new absorption peak appears in the visible
  range, indicating that oxygen deficiency creates sub-gap states.
  This would confirm mechanism #1 (oxygen-deficient Bi-rich phase).

## Alternative: candidate-phase absorption

Instead of creating a vacancy in supercell BGO, you can compute the
optical absorption of each plausible redeposition phase directly:

```bash
python phase_diagram.py
mpirun -np 4 pw.x < inputs/phases/Bi2O3_beta_scf.in > out/phase_beta.out
# ... etc for each phase
```

The phases with strong ε₂ in the visible range are the likely
culprits.  This avoids the supercell-size problem entirely and is
computationally cheaper.

See `phase_diagram.py --list` for all available phases.

## Notes

- The PBE functional underestimates the band gap (3.4 vs 4.7 eV).
  For definitive results, follow up with PBE0 or HSE06.
- Spin-orbit coupling is included (`lspinorb = .true.`) because Bi
  is a heavy element.  If `loptics` fails with non-collinear
  magnetism, re-run the NSCF step without `lspinorb`.
- The 2×1×1 supercell (151 atoms, one O removed) is a trade-off
  between accuracy and compute time.  A 2×2×2 supercell (607 atoms)
  is better but needs a cluster.
- Budget: ~2 h on 4 cores for the pristine cell, ~8 h for 2×1×1 vacancy.
