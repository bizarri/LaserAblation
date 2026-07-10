"""
Plot the frequency-dependent dielectric function from QE output.

Reads the `prefix.eps` (or `prefix.epsilon`) files produced by pw.x
when `loptics = .true.` is set in &INPUTPP.

Usage:
  python plot_dielectric.py out/bgo.eps  [--label "pristine"]
  python plot_dielectric.py out/bgo.eps out/bgo_vo.eps  --labels pristine vacancy
"""
import argparse
import re
import numpy as np
import matplotlib.pyplot as plt


def parse_eps(path):
    """
    Parse a QE epsilon / eps file.

    Format (one block per k-point or per transition):
      # pppp  ik  ibnd jbnd  energy(eV)  eps1  eps2  ...
    or the simpler aggregate format:
      # Energy [eV]    eps1    eps2
    """
    energies, eps1, eps2 = [], [], []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                e = float(parts[0])
                e1 = float(parts[1])
                e2 = float(parts[2])
            except ValueError:
                continue
            # QE sometimes outputs multiple blocks; we take the first
            # full spectrum block (the last one is summed over all k)
            energies.append(e)
            eps1.append(e1)
            eps2.append(e2)

    if not energies:
        raise ValueError(f"No parseable data in {path}")

    arr = np.column_stack([energies, eps1, eps2])
    # Average over degenerate blocks (common in QE)
    unique_e, idx = np.unique(arr[:, 0], return_index=True)
    if len(unique_e) < len(arr) * 0.9:  # many duplicates → average
        eps1_avg = np.zeros_like(unique_e)
        eps2_avg = np.zeros_like(unique_e)
        for i, e in enumerate(unique_e):
            mask = np.abs(arr[:, 0] - e) < 1e-4
            eps1_avg[i] = arr[mask, 1].mean()
            eps2_avg[i] = arr[mask, 2].mean()
        return unique_e, eps1_avg, eps2_avg
    else:
        return arr[:, 0], arr[:, 1], arr[:, 2]


def main():
    ap = argparse.ArgumentParser(
        description="Plot dielectric function from QE output")
    ap.add_argument("files", nargs="+", help="Path(s) to .eps file(s)")
    ap.add_argument("--labels", nargs="+", default=None,
                    help="Legend labels (one per file)")
    ap.add_argument("--output", "-o", default="dielectric_comparison.png",
                    help="Output plot path")
    ap.add_argument("--e-min", type=float, default=0,
                    help="Energy min [eV]")
    ap.add_argument("--e-max", type=float, default=10,
                    help="Energy max [eV]")
    ap.add_argument("--show", action="store_true",
                    help="Display plot interactively")
    args = ap.parse_args()

    if args.labels and len(args.labels) != len(args.files):
        raise ValueError("--labels must match number of files")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6), sharex=True)

    for i, fpath in enumerate(args.files):
        label = args.labels[i] if args.labels else Path(fpath).stem
        e, e1, e2 = parse_eps(fpath)

        mask = (e >= args.e_min) & (e <= args.e_max)
        ax1.plot(e[mask], e1[mask], label=label)
        ax2.plot(e[mask], e2[mask], label=label)

    ax1.set_ylabel("ε₁ (real)")
    ax1.legend()
    ax1.grid(alpha=0.3)
    ax1.axhline(0, color="k", lw=0.5)

    ax2.set_ylabel("ε₂ (imaginary) — absorption")
    ax2.set_xlabel("Energy [eV]")
    ax2.legend()
    ax2.grid(alpha=0.3)

    # Colour bar for visible range
    visible = (1.59, 3.26)  # 780–380 nm in eV
    for ax in (ax1, ax2):
        ax.axvspan(*visible, color="yellow", alpha=0.08, label="visible")
    ax2.axvspan(*visible, color="yellow", alpha=0.08, label="visible")

    plt.tight_layout()
    plt.savefig(args.output, dpi=150)
    print(f"Saved {args.output}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    from pathlib import Path
    main()
