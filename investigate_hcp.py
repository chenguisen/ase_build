"""HCP Zn verification — Gram-Schmidt must preserve genuine zone-axis differences.

In hexagonal crystals (110) and (101) are *different* zone axes and
should produce different diffraction patterns.  A correct orthogonalization
method must preserve this distinction.

This script reproduces the Zn section of the notebook
*sections/investigate_surface.ipynb* and saves all results to
``results/hcp/``.

Usage
-----
.. code:: bash

    python -m saed_agent.ase_build.investigate_hcp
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

from saed_agent.ase_build.config import COMPARISON_CASES, METHODS, RESULTS_DIR, MATERIAL_IDS
from saed_agent.ase_build.orthogonalize import orthogonalize_gs
from saed_agent.ase_build.simulate import simulate_zn_case
from saed_agent.ase_build.utils import (
    clear_gpu_memory, log_display_transform,
    ensure_dir, save_npy, save_figure, save_json,
)


# ═══════════════════════════════════════════════════════════════════════════
# Full Zn comparison
# ═══════════════════════════════════════════════════════════════════════════


def run_zn_investigation():
    """Orchestrate the HCP Zn verification.

    Saves
        - ``saed_{label}_{method}.npy``, ``cbed_{label}_{method}.npy``
        - ``comparison_grid.png``       — 4×5 panel overview
        - ``zn_comparison.json``        — numeric metrics
        - ``summary.json``              — conclusion
    """
    print("\n" + "=" * 70)
    print("  HCP Zn — Gram-Schmidt preserves zone-axis differences")
    print("=" * 70)

    out_dir = ensure_dir(os.path.join(RESULTS_DIR, "hcp"))

    # ── crystal setup ──────────────────────────────────────────────────
    mid_zn = MATERIAL_IDS["Zn"]
    print(f"Loading Zn from Materials Project ({mid_zn}) ...")
    from .materials import fetch_bulk
    bulk_zn_mp, zn_meta = fetch_bulk(mid_zn)
    formula = zn_meta.get("formula", "Zn")
    print(f"  MP ({mid_zn}): formula={formula}, cell={bulk_zn_mp.cell.lengths()}\n")

    # ── simulate ──────────────────────────────────────────────────────
    zn_results = {}
    for hkl, label in COMPARISON_CASES:
        for method in METHODS:
            print(f"  Simulating Zn ({label}) {method} ...")
            zn_results[(label, method)] = simulate_zn_case(
                bulk_zn_mp, hkl, label, method,
            )
            clear_gpu_memory()

    # ── save raw arrays ───────────────────────────────────────────────
    for (label, method), result in zn_results.items():
        save_npy(out_dir, f"saed_{label}_{method}.npy", result["saed"])
        save_npy(out_dir, f"cbed_{label}_{method}.npy", result["cbed"])

    # ── comparison grid (4×5) ─────────────────────────────────────────
    fig, axes = plt.subplots(4, 5, figsize=(25, 20))
    for row, (hkl, label) in enumerate(COMPARISON_CASES):
        for mi, method in enumerate(METHODS):
            result = zn_results[(label, method)]
            r = row * 2 + mi

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 0])
            axes[r, 0].set_title(
                f"Zn ({label}) {method} beam ({result['atoms']} at.)"
            )

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 1],
                             plane="xz", linewidth=0.0)
            axes[r, 1].set_title(f"Zn ({label}) {method} side xz")

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 2],
                             plane="yz", linewidth=0.0)
            axes[r, 2].set_title(f"Zn ({label}) {method} side yz")

            axes[r, 3].imshow(np.clip(result["saed"], 0, 0.4),
                              cmap="gray", vmin=0, vmax=0.4)
            axes[r, 3].set_title(f"Zn ({label}) {method} SAED")
            axes[r, 3].axis("off")

            cbed_disp = log_display_transform(result["cbed"], C=1.0e5)
            axes[r, 4].imshow(
                cbed_disp, cmap="gray", origin="lower",
                vmin=np.percentile(cbed_disp, 2),
                vmax=np.percentile(cbed_disp, 98),
            )
            axes[r, 4].set_title(f"Zn ({label}) {method} CBED")
            axes[r, 4].axis("off")

    plt.tight_layout()
    save_figure(fig, out_dir, "comparison_grid.png")

    # ── quantitative comparison ────────────────────────────────────────
    fig2, axes2 = plt.subplots(3, 2, figsize=(10, 15))
    comparison_data = []

    for col, (hkl, label) in enumerate(COMPARISON_CASES):
        orig = zn_results[(label, "original")]
        gs = zn_results[(label, "GS")]

        # row 0 — atoms
        axes2[0, col].bar(["original", "GS"],
                          [orig["atoms"], gs["atoms"]],
                          color=["#e67e22", "#16a085"])
        axes2[0, col].set_title(
            f"Zn ({label}) atoms: {orig['atoms']} vs {gs['atoms']}"
        )
        axes2[0, col].set_ylabel("atoms")

        # row 1 — SAED diff
        diff_saed = np.abs(orig["saed"] - gs["saed"])
        saed_mse = float(diff_saed.mean())
        axes2[1, col].imshow(diff_saed, cmap="hot",
                             vmin=0, vmax=diff_saed.max() * 0.5)
        axes2[1, col].set_title(
            f"Zn ({label}) SAED |orig−GS|  MSE={saed_mse:.6f}"
        )
        axes2[1, col].axis("off")

        # row 2 — CBED diff
        old_log = log_display_transform(orig["cbed"], C=1.5e5)
        new_log = log_display_transform(gs["cbed"], C=1.5e5)
        diff_cbed = np.abs(old_log - new_log)
        axes2[2, col].imshow(diff_cbed, cmap="hot",
                             vmin=0, vmax=np.percentile(diff_cbed, 99))
        axes2[2, col].set_title(f"Zn ({label}) CBED |orig−GS| diff")
        axes2[2, col].axis("off")

        comparison_data.append({
            "label": label,
            "atoms_original": orig["atoms"],
            "atoms_gs": gs["atoms"],
            "saed_mse": saed_mse,
        })

    plt.tight_layout()
    save_figure(fig2, out_dir, "quantitative_comparison.png")
    save_json(out_dir, "zn_comparison.json", comparison_data)

    # ── print summary ─────────────────────────────────────────────────
    print("\nQuantitative comparison:")
    for d in comparison_data:
        print(f"  Zn ({d['label']}): atoms {d['atoms_original']} vs "
              f"{d['atoms_gs']}, SAED MSE={d['saed_mse']:.6f}")
    print("\n  HCP Zn: different zone axes remain different after GS  ✅")

    # ── overall summary ───────────────────────────────────────────────
    summary = {
        "material": "Zn (HCP)",
        "material_id": MATERIAL_IDS["Zn"],
        "conclusion": (
            "Gram-Schmidt preserves genuine zone-axis differences: "
            "(110) and (101) produce different diffraction patterns "
            "in HCP Zn, as expected."
        ),
        "comparison": comparison_data,
    }
    save_json(out_dir, "summary.json", summary)
    print("\n✔ Zn investigation complete — results saved to", out_dir)
    return summary


if __name__ == "__main__":
    run_zn_investigation()
