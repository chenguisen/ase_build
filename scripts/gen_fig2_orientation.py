#!/usr/bin/env python3
"""Figure 2: Orientation-dependence of integer-n search in abTEM.

Compares abTEM's native orthogonalize_cell vs the recommended orthogonalize_gs
(abTEM + GS fallback) for three equivalent FCC {112} zone axes:
(112), (121), (211).

Key finding: abTEM's integer-n search treats equivalent Miller indices
inconsistently. orthogonalize_gs recovers all three.

Output: results/fig_0_orientation_dependence.png  (300 dpi)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface
from orthogonalize import orthogonalize_gs
import abtem

def main():
    al, _ = load_bulks()

    zones = [((1,1,2),"112"), ((1,2,1),"121"), ((2,1,1),"211")]
    results = []

    for hkl, zl in zones:
        raw = ase_surface(al, hkl, layers=3, periodic=True)
        gs = orthogonalize_gs(raw)          # recommended method
        try:
            ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
            if isinstance(ab, tuple): ab = ab[0]
        except:
            ab = raw

        def metrics(atoms):
            cell = np.array(atoms.cell)
            off = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))
            return {"atoms": len(atoms), "off": off}

        saed_ab = None
        try:
            saed_ab = simulate_saed(ab * (4,4,10))
        except Exception as e:
            print(f"  {zl} abTEM SAED: {e}")
        saed_gs = None
        try:
            saed_gs = simulate_saed(gs * (4,4,10))
        except Exception as e:
            print(f"  {zl} GS SAED: {e}")

        results.append({
            "zone": zl,
            "gs": gs, "ab": ab,
            "m_gs": metrics(gs), "m_ab": metrics(ab),
            "saed_gs": saed_gs, "saed_ab": saed_ab,
        })
        ab_status = f"abTEM: {metrics(ab)['atoms']}at off={metrics(ab)['off']:.2e}"
        gs_status = f"GS: {metrics(gs)['atoms']}at off={metrics(gs)['off']:.2e}"
        print(f"  {zl}: {ab_status} | {gs_status}")

    # ── Figure: 2 rows × 3 columns ──
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.subplots_adjust(wspace=0.12, hspace=0.32, left=0.06, right=0.98, top=0.92, bottom=0.05)
    fig.suptitle("Orientation dependence: abTEM (top) vs orthogonalize_gs (bottom) for FCC {112}",
                 fontsize=14, y=1.02)

    for ci, rz in enumerate(results):
        zl = rz["zone"]

        # Row 0: abTEM
        ax0 = axes[0, ci]
        img = rz["saed_ab"]
        m = rz["m_ab"]
        if img is not None:
            ax0.imshow(np.clip(img,0,0.4), cmap="gray", vmin=0, vmax=0.4, origin="lower")
        else:
            ax0.text(0.5, 0.5, "FAILED", ha="center", va="center",
                     transform=ax0.transAxes, fontsize=14, color="red",
                     bbox=dict(boxstyle="round", facecolor="white"))
        info = f"abTEM ({zl})\n{m['atoms']} at.  off={m['off']:.2e}"
        clr = "#d33" if m['off'] > 1e-10 else "black"
        ax0.set_title(info, fontsize=12, fontweight="bold", pad=5, color=clr)
        ax0.set_xlabel("x (px)", fontsize=11)
        ax0.set_ylabel("y (px)", fontsize=11)
        ax0.tick_params(labelsize=9)

        # Row 1: orthogonalize_gs
        ax1 = axes[1, ci]
        img = rz["saed_gs"]
        m = rz["m_gs"]
        if img is not None:
            ax1.imshow(np.clip(img,0,0.4), cmap="gray", vmin=0, vmax=0.4, origin="lower")
        else:
            ax1.text(0.5, 0.5, "FAILED", ha="center", va="center",
                     transform=ax1.transAxes, fontsize=14, color="red",
                     bbox=dict(boxstyle="round", facecolor="white"))
        ax1.set_title(f"GS ({zl})\n{m['atoms']} at.  off={m['off']:.2e}",
                      fontsize=12, fontweight="bold", pad=5)
        ax1.set_xlabel("x (px)", fontsize=11)
        ax1.set_ylabel("y (px)", fontsize=11)
        ax1.tick_params(labelsize=9)

    # Panel labels (a)-(f)
    for idx, ax in enumerate(axes.flat):
        ax.text(0.03, 0.88, ["(a)","(b)","(c)","(d)","(e)","(f)"][idx],
                transform=ax.transAxes, fontsize=13, fontweight="bold",
                va="top", color="white",
                bbox=dict(boxstyle="round,pad=0.1", facecolor="black", alpha=0.6))

    out = os.path.join(RESULTS, "fig_2_orientation_dependence.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"\nSaved: {out}")

    # Summary table
    print(f"\n{'ZA':>6s} {'Method':>20s} {'Atoms':>6s} {'Off(A)':>10s} {'SAED':>6s}")
    print("-" * 50)
    for rz in results:
        for method, key, skey in [("abTEM native","m_ab","saed_ab"), ("orthogonalize_gs","m_gs","saed_gs")]:
            m = rz[key]
            ok = "OK" if rz[skey] is not None else "FAIL"
            print(f"{rz['zone']:>6s} {method:>20s} {m['atoms']:>6d} {m['off']:>10.2e} {ok:>6s}")

if __name__ == "__main__":
    main()
