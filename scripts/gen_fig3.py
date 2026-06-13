#!/usr/bin/env python3
"""Figure 3: Al indexed SAED — spot detection and FCC [110] zone axis verification.

Output: results/fig_3_al_indexed.png  (300 dpi, publication quality)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    al, _ = load_bulks()
    zl, hkl = "110", (1,1,0)
    raw = ase_surface(al, hkl, layers=3, periodic=True)
    gs = build_gs_abtem(raw)[0]
    saed = simulate_saed(gs * (4, 4, 10))
    spots, dists = detect_spots(saed)
    cy = saed.shape[0] // 2

    fig, axes = plt.subplots(1, 2, figsize=(14, 6.5))
    fig.subplots_adjust(wspace=0.15, left=0.06, right=0.98, top=0.95, bottom=0.08)

    ax_img = axes[0]
    ax_img.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    for s in spots[:8]:
        ax_img.plot(s[1], s[0], "ro", ms=7, fillstyle="none", mew=2)
    ax_img.set_title(f"Al ({zl}) — indexed spots", fontsize=22, fontweight="bold", pad=8)
    ax_img.set_xlabel("x (pixels)", fontsize=18)
    ax_img.set_ylabel("y (pixels)", fontsize=18)
    ax_img.tick_params(labelsize=15)

    ax_sp = axes[1]
    dx = spots[:8, 1] - cy
    dy = spots[:8, 0] - cy
    d_short = np.sqrt(dx**2 + dy**2)
    ax_sp.bar(range(len(d_short)), d_short, color="#2196F3", width=0.6)
    ax_sp.set_xlabel("Spot index", fontsize=18)
    ax_sp.set_ylabel("Distance from centre (px)", fontsize=18)
    ax_sp.set_title("Spot distances", fontsize=22, fontweight="bold", pad=8)
    ax_sp.tick_params(labelsize=15)
    for i in range(min(4, len(dx))):
        ax_sp.text(i, d_short[i] + 2, f"({dx[i]:.0f},{dy[i]:.0f})", ha="center", fontsize=13)

    if len(d_short) >= 4 and dy[0] != 0:
        ratio = abs(dx[0] / dy[0])
        ax_sp.text(0.95, 0.05, f"dx/dy = {ratio:.3f}\nTheory: √2 ≈ 1.414\nDev: {abs(ratio-1.414)/1.414*100:.1f}%",
                   ha="right", va="bottom", transform=ax_sp.transAxes, fontsize=15,
                   bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f5f5", edgecolor="#ddd"))

    out = os.path.join(RESULTS, "fig_3_al_indexed.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved: {out}")

if __name__ == "__main__":
    main()
