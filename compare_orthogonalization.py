#!/usr/bin/env python3
"""
Compare orthogonalization methods on slab structures.

One figure per zone axis, comparing FCC (Al) vs HCP (Zn)
across three methods (raw / GS / abTEM), each with three views.

Usage
-----
.. code:: bash

    python saed_agent/ase_build/compare_orthogonalization.py
"""

import os
import sys
from pathlib import Path

_PROJ = Path(__file__).resolve().parents[2]
if str(_PROJ) not in sys.path:
    sys.path.insert(0, str(_PROJ))

import numpy as np
import abtem
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from ase.build import surface

from saed_agent.ase_build.config import RESULTS_DIR
from saed_agent.ase_build.orthogonalize import orthogonalize_gs
from saed_agent.ase_build.materials import fetch_bulk
from saed_agent.ase_build.utils import ensure_dir


CRYSTALS = [
    ("Al", "mp-134", "FCC"),
    ("Zn", "mp-79",  "HCP"),
]

ZONE_AXES = [(1, 1, 0), (1, 0, 1), (0, 0, 1),
             (1, 0, 0), (1, 1, 2), (2, 1, 1)]

METHODS = ["raw", "GS", "abTEM"]
VIEWS = ["xy", "xz", "yz"]
VIEW_LABELS = ["beam (xy)", "side (xz)", "side (yz)"]


def za_label(hkl):
    return "".join(str(x) for x in hkl)


def cell_orthogonality(atoms):
    cell = np.array(atoms.cell)
    off = np.max(np.abs(cell - np.diag(np.diag(cell))))
    return off


def build_slabs(bulk, hkl):
    slab = surface(bulk, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(slab)
    ab = abtem.orthogonalize_cell(slab, max_repetitions=5)
    if isinstance(ab, tuple):
        ab = ab[0]
    return {"raw": slab, "GS": gs, "abTEM": ab}


def make_one_figure(name, mid, struct, hkl, out_dir):
    """One figure per (crystal, zone_axis): 3 rows (methods) x 3 cols (views)."""
    zl = za_label(hkl)
    n_rows = len(METHODS)
    n_cols = len(VIEWS)

    out_file = os.path.join(out_dir, f"orthogonalization_{name.lower()}_{zl}.png")

    fig = plt.figure(figsize=(n_cols * 3.5, n_rows * 2.5))
    gs = GridSpec(n_rows, n_cols, figure=fig, hspace=0.30, wspace=0.25)

    print(f"\n=== {name} ({struct[:3]})  za=[{zl}] ===")
    print(f"  {'method':6s}  {'ortho?':6s}  {'off-diag':>10s}  atoms")
    print(f"  {'-'*6}  {'-'*6}  {'-'*10}  {'-'*5}")

    bulk, _ = fetch_bulk(mid)

    for mi, method in enumerate(METHODS):
        slabs = build_slabs(bulk, hkl)
        atoms = slabs[method]
        off = cell_orthogonality(atoms)
        ok = off < 1e-6
        marker = "OK" if ok else f"OFF({off:.2f})"
        print(f"  {method:6s}  {marker:6s}  {off:10.4e}  {len(atoms):>5d}")

        for vi, view in enumerate(VIEWS):
            ax = fig.add_subplot(gs[mi, vi])

            try:
                abtem.show_atoms(atoms, ax=ax, plane=view, scale=0.7, title="")
            except Exception as e:
                ax.text(0.5, 0.5, f"err: {e}", ha="center", va="center")
                ax.set_xlim(0, 1)
                ax.set_ylim(0, 1)

            if vi == 0:
                ax.set_ylabel(method, fontsize=9)
            if mi == 0:
                ax.set_title(VIEW_LABELS[vi], fontsize=9)

    fig.suptitle(f"{name} ({struct})  za=[{zl}]  -- Orthogonalization",
                 fontsize=13, y=0.97)
    fig.savefig(out_file, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {out_file}")
    return out_file


def main():
    out_dir = ensure_dir(os.path.join(RESULTS_DIR))
    files = []
    for hkl in ZONE_AXES:
        for name, mid, struct in CRYSTALS:
            f = make_one_figure(name, mid, struct, hkl, out_dir)
            files.append(f)
    print(f"\nDone: {len(files)} figures\n" + "\n".join(files))


if __name__ == "__main__":
    main()
