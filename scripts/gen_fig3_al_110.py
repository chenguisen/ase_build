#!/usr/bin/env python3
"""Figure 3: Al (110) — raw vs GS vs abTEM (3×3 grid)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    al, _ = load_bulks()
    raw = ase_surface(al, (1,1,0), layers=3, periodic=True)
    gs = pure_gs(raw)
    import abtem; ab_raw = raw
    try:
        import abtem; r = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(r, tuple): ab = r[0]
        else: ab = r
    except: ab = raw
    slabs = {"raw": raw, "GS": gs, "abTEM": ab}

    fig, axes = plt.subplots(3, 3, figsize=(16, 12))
    fig.subplots_adjust(wspace=0.12, hspace=0.32, left=0.06, right=0.98, top=0.92, bottom=0.05)
    simg = {}
    for m in ["raw", "GS", "abTEM"]:
        try: simg[m] = simulate_saed(slabs[m] * (4, 4, 10))
        except: simg[m] = None

    # Panel labels (a)~(i) top-left corner
    panel_labels = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)", "(g)", "(h)", "(i)"]
    for idx, ax in enumerate(axes.flat):
        ax.text(0.03, 0.88, panel_labels[idx], transform=ax.transAxes,
                fontsize=13, fontweight="bold", va="top", color="white",
                bbox=dict(boxstyle="round,pad=0.1", facecolor="black", alpha=0.6))

    for mi, m in enumerate(["raw", "GS", "abTEM"]):
        at = slabs[m]; off = cell_off_diag(at)
        plot_atoms(axes[0, mi], at * (4, 4, 10), f"110 {m}  {len(at)} at.  off={off:.3f}")
        ax = axes[1, mi]; img = simg.get(m)
        if img is not None:
            ax.imshow(np.clip(img,0,0.4),cmap="gray",vmin=0,vmax=0.4,origin="lower")
        ax.set_xlabel("x (px)",fontsize=12); ax.set_ylabel("y (px)",fontsize=12)
        ax.tick_params(labelsize=10)

    for di,(l,a,b) in enumerate([("raw vs GS","raw","GS"),("GS vs abTEM","GS","abTEM"),("raw vs abTEM","raw","abTEM")]):
        ax = axes[2,di]; ia, ib = simg.get(a), simg.get(b)
        if ia is not None and ib is not None:
            d = np.abs(np.clip(ia,0,0.4)-np.clip(ib,0,0.4)); mx = d.max() if d.max()>0 else 0.01
            ax.imshow(d,cmap="hot",vmin=0,vmax=mx,origin="lower")
            ax.set_title(f"{l}  MSE={float(np.mean(d**2)):.2e}", fontsize=12)
        ax.set_xlabel("x (px)",fontsize=11); ax.tick_params(labelsize=10)

    fig.savefig(os.path.join(RESULTS,"fig_3_al_110.png"), dpi=300); plt.close(fig)
    print("Saved: fig_3_al_110.png")

if __name__ == "__main__": main()
