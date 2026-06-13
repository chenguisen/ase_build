#!/usr/bin/env python3
"""Figure 1: Al (110) — comparison of raw, GS, and abTEM orthogonalization.

Output: results/fig_1_al_110.png  (300 dpi, publication quality)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface

def main():
    al, _ = load_bulks()
    raw = ase_surface(al, (1,1,0), layers=3, periodic=True)
    gs, ab = build_gs_abtem(raw)
    slabs = {"raw": raw, "GS": gs, "abTEM": ab}

    fig, axes = plt.subplots(3, 3, figsize=(15, 8.5))
    fig.subplots_adjust(wspace=0.10, hspace=0.08, left=0.07, right=0.98, top=0.94, bottom=0.05)

    import abtem as _abtem
    simg = {}
    for m in ["raw", "GS", "abTEM"]:
        rep = slabs[m] * (4, 4, 10)
        try:
            simg[m] = simulate_saed(rep)
        except Exception as e:
            print(f"  {m} SAED failed: {e}")
            simg[m] = None

    for mi, m in enumerate(["raw", "GS", "abTEM"]):
        at = slabs[m]
        off = cell_off_diag(at)

        # Row 0: supercell
        ax_a = axes[0, mi]
        try:
            _abtem.show_atoms(at * (4, 4, 10), ax=ax_a, plane="xy", scale=0.6)
        except Exception:
            ax_a.text(0.5, 0.5, "FAIL", ha="center", va="center", transform=ax_a.transAxes)
        ax_a.set_title(f"110 {m}  {len(at)} at.  off={off:.3f}", fontsize=18, fontweight="bold", pad=4)
        ax_a.tick_params(labelsize=12)

        # Row 1: SAED
        ax_s = axes[1, mi]
        img = simg.get(m)
        if img is not None:
            ax_s.imshow(np.clip(img, 0, 0.4), cmap="gray", vmin=0, vmax=0.4, origin="lower")
        else:
            ax_s.text(0.5, 0.5, "FAIL", ha="center", va="center", transform=ax_s.transAxes)
        ax_s.set_xlabel("x (px)", fontsize=16)
        ax_s.set_ylabel("y (px)", fontsize=16)
        ax_s.tick_params(labelsize=13)

    # Row 2: difference maps
    for di, (lbl, a, b) in enumerate([("raw vs GS", "raw", "GS"),
                                       ("GS vs abTEM", "GS", "abTEM"),
                                       ("raw vs abTEM", "raw", "abTEM")]):
        ax_d = axes[2, di]
        ia, ib = simg.get(a), simg.get(b)
        if ia is None or ib is None:
            ax_d.text(0.5, 0.5, "N/A", ha="center", va="center", transform=ax_d.transAxes)
        else:
            d = np.abs(np.clip(ia, 0, 0.4) - np.clip(ib, 0, 0.4))
            mx = d.max() if d.max() > 0 else 0.01
            ax_d.imshow(d, cmap="hot", vmin=0, vmax=mx, origin="lower")
            ax_d.set_title(f"{lbl}  MSE={float(np.mean(d**2)):.2e}", fontsize=16)
        ax_d.set_xlabel("x (px)", fontsize=15)
        ax_d.tick_params(labelsize=13)

    out = os.path.join(RESULTS, "fig_1_al_110.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
