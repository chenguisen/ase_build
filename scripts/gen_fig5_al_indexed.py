#!/usr/bin/env python3
"""Figure 5: Al indexed SAED — spot detection + FCC [110] zone axis verification."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    al, _ = load_bulks()
    raw = ase_surface(al, (1,1,0), layers=3, periodic=True)
    gs = build_gs_abtem(raw)[0]
    saed = simulate_saed(gs * (4, 4, 10))
    spots, dists = detect_spots(saed)
    cy = saed.shape[0] // 2

    fig, axes = plt.subplots(1, 2, figsize=(14, 6), constrained_layout=True)
    for ax, lbl in zip(axes, ["(a)", "(b)"]):
        ax.text(0.03, 0.88, lbl, transform=ax.transAxes, fontsize=16,
                fontweight="bold", va="top", color="white",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="black", alpha=0.6))
    ax_img = axes[0]
    ax_img.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    for s in spots[:8]:
        ax_img.plot(s[1], s[0], "ro", ms=6, fillstyle="none", mew=1.5)
    ax_img.set_title("Al (110) — indexed spots", fontsize=18, fontweight="bold", pad=8)
    ax_img.set_xlabel("x (pixels)", fontsize=15); ax_img.set_ylabel("y (pixels)", fontsize=15)
    ax_img.tick_params(labelsize=13)

    ax_sp = axes[1]
    dx, dy = spots[:8,1]-cy, spots[:8,0]-cy
    d_short = np.sqrt(dx**2+dy**2)
    ax_sp.bar(range(len(d_short)), d_short, color="#2196F3", width=0.6)
    ax_sp.set_xlabel("Spot index", fontsize=15); ax_sp.set_ylabel("Distance (px)", fontsize=15)
    ax_sp.set_title("Spot distances", fontsize=18, fontweight="bold", pad=8)
    ax_sp.tick_params(labelsize=13)
    for i in range(min(4,len(dx))):
        ax_sp.text(i, d_short[i]+2, f"({dx[i]:.0f},{dy[i]:.0f})", ha="center", fontsize=12)

    if len(d_short)>=4 and dy[0]!=0:
        r = abs(dx[0]/dy[0])
        ax_sp.text(0.95,0.05,f"dx/dy = {r:.3f}\nTheory: √2 ≈ 1.414\nDev: {abs(r-1.414)/1.414*100:.1f}%",
                   ha="right",va="bottom",transform=ax_sp.transAxes,fontsize=13,
                   bbox=dict(boxstyle="round,pad=0.2",facecolor="#f5f5f5",edgecolor="#ddd"))

    fig.savefig(os.path.join(RESULTS,"fig_5_al_indexed.png"), dpi=300); plt.close(fig)
    print("Saved: fig_5_al_indexed.png")

if __name__ == "__main__": main()
