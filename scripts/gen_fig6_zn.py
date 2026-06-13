#!/usr/bin/env python3
"""Figure 8: Zn (110) + (101) combined panel — GS preserves zone-axis differences."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    zn, _ = load_bulks()
    fig, axes = plt.subplots(1, 2, figsize=(14, 7), constrained_layout=True)

    for ax, (hkl, zl) in zip(axes, [((1,1,0),"110"), ((1,0,1),"101")]):
        raw = ase_surface(zn, hkl, layers=3, periodic=True)
        gs = build_gs_abtem(raw)[0]
        saed = simulate_saed(gs * (4, 4, 10))
        off = cell_off_diag(gs)
        ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
        ax.set_title(f"Zn ({zl}) — GS  {len(gs)} at.  off={off:.2e}",
                     fontsize=18, fontweight="bold", pad=8)
        ax.set_xlabel("x (pixels)", fontsize=14)
        ax.set_ylabel("y (pixels)", fontsize=14)
        ax.tick_params(labelsize=12)

    # Panel labels (upper-left corner, inside axes)
    for ax, lbl in zip(axes, ["(a) Zn (110)", "(b) Zn (101)"]):
        ax.text(0.03, 0.88, lbl, transform=ax.transAxes, fontsize=16,
                fontweight="bold", color="white", va="top",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="black", alpha=0.6))

    fig.savefig(os.path.join(RESULTS, "fig_6_zn_atomic.png"), dpi=300)
    plt.close(fig)
    print("Saved: fig_6_zn_atomic.png")

if __name__ == "__main__":
    main()
