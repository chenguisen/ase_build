#!/usr/bin/env python3
"""Figure 6: Zn (110) and (101) — combined panel verifying GS preserves zone-axis differences.

Output: results/fig_6_zn.png  (300 dpi, publication quality)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    zn, _ = load_bulks()
    fig, axes = plt.subplots(1, 2, figsize=(14, 7.5))
    fig.subplots_adjust(wspace=0.06, left=0.02, right=0.98, top=0.94, bottom=0.04)

    for ax, (hkl, zl) in zip(axes, [((1,1,0),"110"), ((1,0,1),"101")]):
        raw = ase_surface(zn, hkl, layers=3, periodic=True)
        gs = build_gs_abtem(raw)[0]
        saed = simulate_saed(gs * (4, 4, 10))
        off = cell_off_diag(gs)

        ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
        ax.axis("off")
        ax.set_title(f"Zn ({zl}) — GS  {len(gs)} at.\noff = {off:.2e}",
                     fontsize=20, fontweight="bold", pad=10, linespacing=1.3)

    # Panel labels
    for ax, lbl in zip(axes, ["(a) Zn (110)", "(b) Zn (101)"]):
        ax.text(0.03, 0.97, lbl, transform=ax.transAxes, fontsize=18,
                fontweight="bold", color="white", va="top",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="black", alpha=0.6))

    out = os.path.join(RESULTS, "fig_6_zn.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved: {out}")

if __name__ == "__main__":
    main()
