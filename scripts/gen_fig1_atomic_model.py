#!/usr/bin/env python3
"""Figure 1 (atomic): Atom supercell comparison for FCC {112} family.

Shows 4x4x1 supercell structures for (112), (121), (211) under
abTEM native orthogonalize_cell vs pure Gram-Schmidt.

Output: results/fig_1_atomic_model.png  (300 dpi)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from scripts.fig_utils import *
from ase.build import surface as ase_surface
from ase import Atoms
import abtem

def pure_gs(atoms_in):
    cell = np.array(atoms_in.cell, dtype=float)
    v1, v2, v3 = cell[0], cell[1], cell[2]
    v2_new = v2 - np.dot(v2, v1) / np.dot(v1, v1) * v1
    result = Atoms(symbols=atoms_in.get_chemical_symbols(),
                   positions=atoms_in.get_positions().copy(),
                   cell=np.array([v1, v2_new, v3]), pbc=atoms_in.pbc)
    result.wrap()
    return result

def draw_supercell(ax, atoms, title):
    pos = atoms.get_positions()
    cell = atoms.cell
    x, y = pos[:, 0], pos[:, 1]
    sym = atoms.get_chemical_symbols()
    for si in sorted(set(sym)):
        mask = [s == si for s in sym]
        ax.scatter(np.array(x)[mask], np.array(y)[mask], s=20, alpha=0.85,
                   edgecolors="k", linewidths=0.3, label=si)
    cx = [0, cell[0,0], cell[0,0]+cell[1,0], cell[1,0], 0]
    cy = [0, cell[0,1], cell[0,1]+cell[1,1], cell[1,1], 0]
    ax.plot(cx, cy, "k-", linewidth=0.8, alpha=0.4)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title(title, fontsize=11, fontweight="bold", pad=5)
    ax.tick_params(labelsize=8)
    ax.set_xlabel("x (A)", fontsize=9)
    ax.set_ylabel("y (A)", fontsize=9)

def main():
    al, _ = load_bulks()
    zones = [((1,1,2),"112"), ((1,2,1),"121"), ((2,1,1),"211")]

    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    fig.subplots_adjust(wspace=0.12, hspace=0.32, left=0.06, right=0.98, top=0.92, bottom=0.05)
    fig.suptitle("Atom models for FCC {112} family: abTEM (top) vs pure Gram-Schmidt (bottom)",
                 fontsize=14, y=1.02)

    for ci, (hkl, zl) in enumerate(zones):
        raw = ase_surface(al, hkl, layers=3, periodic=True)
        gs = pure_gs(raw)
        try:
            ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
            if isinstance(ab, tuple): ab = ab[0]
        except:
            ab = raw

        ax0 = axes[0, ci]
        m_ab = {"atoms": len(ab), "off": cell_off_diag(ab)}
        draw_supercell(ax0, ab * (4, 4, 1),
                       f"abTEM ({zl})\n{m_ab['atoms']} at.  off={m_ab['off']:.2e}")
        if m_ab["off"] > 1e-10:
            ax0.set_facecolor("#ffeeee")

        ax1 = axes[1, ci]
        m_gs = {"atoms": len(gs), "off": cell_off_diag(gs)}
        draw_supercell(ax1, gs * (4, 4, 1),
                       f"GS ({zl})\n{m_gs['atoms']} at.  off={m_gs['off']:.2e}")

    for idx, ax in enumerate(axes.flat):
        ax.text(0.03, 0.88, ["(a)","(b)","(c)","(d)","(e)","(f)"][idx],
                transform=ax.transAxes, fontsize=13, fontweight="bold",
                va="top", color="white",
                bbox=dict(boxstyle="round,pad=0.1", facecolor="black", alpha=0.6))

    out = os.path.join(RESULTS, "fig_1_atomic_model.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved: {out}")

if __name__ == "__main__":
    main()
