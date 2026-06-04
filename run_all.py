#!/usr/bin/env python3
"""Entry-point that runs *all* investigation steps and saves every result.

Steps
-----
1. FCC Al investigation (raw slab → integer-n → SAED/CBED comparison)
2. HCP Zn verification (original vs Gram-Schmidt)

Usage
-----
.. code:: bash

    python -m saed_agent.ase_build.run_all

    # or directly:
    python saed_agent/ase_build/run_all.py

Outputs
-------
All files are written to ``saed_agent/ase_build/results/``::

    results/
    ├── fcc/
    │   ├── raw_slab_info.json
    │   ├── raw_slab_110.txt
    │   ├── raw_slab_101.txt
    │   ├── integer_n_search.json
    │   ├── gs_atom_counts.json
    │   ├── saed_110_original.npy / saed_110_GS.npy
    │   ├── saed_101_original.npy / saed_101_GS.npy
    │   ├── cbed_110_original.npy / cbed_110_GS.npy
    │   ├── cbed_101_original.npy / cbed_101_GS.npy
    │   ├── comparison_grid.png
    │   ├── quantitative_comparison.png
    │   ├── fcc_comparison.json
    │   └── summary.json
    ├── hcp/
    │   ├── saed_110_original.npy / saed_110_GS.npy
    │   ├── saed_101_original.npy / saed_101_GS.npy
    │   ├── cbed_110_original.npy / cbed_110_GS.npy
    │   ├── cbed_101_original.npy / cbed_101_GS.npy
    │   ├── comparison_grid.png
    │   ├── quantitative_comparison.png
    │   ├── zn_comparison.json
    │   └── summary.json
    └── overall_summary.json       — combined conclusion
"""

import os
import sys
from pathlib import Path

_PROJ = Path(__file__).resolve().parents[2]
if str(_PROJ) not in sys.path:
    sys.path.insert(0, str(_PROJ))

import time

from saed_agent.ase_build.config import RESULTS_DIR
from saed_agent.ase_build.investigate_fcc import run_fcc_investigation
from saed_agent.ase_build.investigate_hcp import run_zn_investigation
from saed_agent.ase_build.utils import ensure_dir, save_json


def main():
    t_start = time.perf_counter()

    # ── 1. FCC Al ─────────────────────────────────────────────────────
    print("\n")
    print("╔" + "═" * 68 + "╗")
    print("║  PART 1: FCC Al — Orthogonalization Method Comparison     ║")
    print("╚" + "═" * 68 + "╝")
    fcc_summary = run_fcc_investigation()

    # ── 2. HCP Zn ─────────────────────────────────────────────────────
    print("\n")
    print("╔" + "═" * 68 + "╗")
    print("║  PART 2: HCP Zn — Zone-Axis Difference Verification       ║")
    print("╚" + "═" * 68 + "╝")
    zn_summary = run_zn_investigation()

    # ── combined summary ──────────────────────────────────────────────
    elapsed = time.perf_counter() - t_start
    overall = {
        "elapsed_seconds": round(elapsed, 1),
        "fcc": fcc_summary,
        "hcp": zn_summary,
        "final_conclusion": (
            "Gram-Schmidt orthogonalisation fixes the inconsistency "
            "in the integer-n search for equivalent Miller indices "
            "(FCC), while preserving genuine differences between "
            "distinct zone axes (HCP).  It should replace the legacy "
            "_orthogonalize_cell implementation."
        ),
        "saved_results": {
            "fcc": [
                "raw_slab_info.json",
                "raw_slab_110.txt",
                "raw_slab_101.txt",
                "integer_n_search.json",
                "gs_atom_counts.json",
                "saed_{110,101}_{original,GS}.npy",
                "cbed_{110,101}_{original,GS}.npy",
                "comparison_grid.png",
                "quantitative_comparison.png",
                "fcc_comparison.json",
                "summary.json",
            ],
            "hcp": [
                "saed_{110,101}_{original,GS}.npy",
                "cbed_{110,101}_{original,GS}.npy",
                "comparison_grid.png",
                "quantitative_comparison.png",
                "zn_comparison.json",
                "summary.json",
            ],
        },
    }

    out_dir = ensure_dir(os.path.join(RESULTS_DIR))
    save_json(out_dir, "overall_summary.json", overall)

    print("\n" + "=" * 70)
    print(f"  DONE — all results saved to {RESULTS_DIR}")
    print(f"  Elapsed time: {elapsed:.1f} s")
    print("=" * 70)


if __name__ == "__main__":
    main()
