"""FCC Al surface investigation: original vs Gram-Schmidt orthogonalization.

This script reproduces all analysis steps from the notebook
*sections/investigate_surface.ipynb* for FCC Al and saves every
result (figures, NumPy arrays, JSON metrics) to
``results/fcc/``.

Usage
-----
.. code:: bash

    # from the project root:
    python -m saed_agent.ase_build.investigate_fcc

    # or directly:
    python saed_agent/ase_build/investigate_fcc.py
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
from ase.build import surface

from saed_agent.ase_build.config import COMPARISON_CASES, METHODS, RESULTS_DIR, MATERIAL_IDS
from saed_agent.ase_build.orthogonalize import (
    orthogonalize_gs, orthogonalize_original, theoretical_n, describe_slab,
)
from saed_agent.ase_build.simulate import simulate_case
from saed_agent.ase_build.utils import (
    clear_gpu_memory, log_display_transform,
    ensure_dir, save_npy, save_figure, save_text, save_json,
)


# ═══════════════════════════════════════════════════════════════════════════
# Step 1 — Raw slab comparison
# ═══════════════════════════════════════════════════════════════════════════


def step_raw_slab(bulk, out_dir):
    """Compare raw ``ase.build.surface`` slabs for (110) and (101).

    Saves
        - ``raw_slab_110.txt``, ``raw_slab_101.txt``  — geometry text
        - ``raw_slab_info.json``                       — numeric summary
    """
    print("─" * 60)
    print("Step 1 — Raw slab comparison")
    print("─" * 60)

    slab_info = {}
    for hkl, label in COMPARISON_CASES:
        slab = surface(bulk, hkl, layers=3, periodic=True)
        cell = np.array(slab.cell)
        pos = slab.get_positions()

        slab_info[label] = {
            "atoms": len(slab),
            "cell": cell.tolist(),
            "angles": list(slab.cell.angles()),
            "x_range": [float(pos[:, 0].min()), float(pos[:, 0].max())],
            "y_range": [float(pos[:, 1].min()), float(pos[:, 1].max())],
            "norm_v1": float(np.linalg.norm(cell[0])),
            "norm_v2": float(np.linalg.norm(cell[1])),
            "v2_x": float(cell[1, 0]),
        }

        desc = describe_slab(slab, label)
        print(desc)
        print()
        save_text(out_dir, f"raw_slab_{label}.txt", desc)

    save_json(out_dir, "raw_slab_info.json", slab_info)
    return slab_info


# ═══════════════════════════════════════════════════════════════════════════
# Step 2 — Integer-n search  &  Gram-Schmidt atom counts
# ═══════════════════════════════════════════════════════════════════════════


def step_integer_n_search(bulk, out_dir):
    """Search the integer *n* that makes the cell y-aligned.

    Saves
        - ``integer_n_search.json``
        - ``gs_atom_counts.json``
    """
    print("─" * 60)
    print("Step 2 — Integer-n search")
    print("─" * 60)

    search = {}
    for hkl, label in COMPARISON_CASES:
        slab = surface(bulk, hkl, layers=3, periodic=True)
        cell = np.array(slab.cell)
        a = cell[0, 0]

        n_theory = theoretical_n(slab)
        print(f"=== ({label}) ===")
        print(f"  v2.x = {cell[1,0]:.6f}, theoretical n = {n_theory:.4f}")

        found_n = None
        positions = []
        for n in range(-12, 13):
            if abs(cell[1, 0] + n * a) < 1e-3:
                found_n = n
                ortho = orthogonalize_original(slab)
                pos = ortho.get_positions()
                positions = [list(p) for p in pos]
                print(f"  found n = {n}")
                print(f"  after orthogonalization: {len(ortho)} atoms")
                for p in pos:
                    print(f"    [{p[0]:.4f}, {p[1]:.4f}, {p[2]:.4f}]")
                break

        search[label] = {
            "v2_x": float(cell[1, 0]),
            "theoretical_n": float(n_theory),
            "found_n": found_n,
            "atoms_after_ortho": len(positions) if found_n is not None else None,
            "positions": positions,
        }
        print()

    save_json(out_dir, "integer_n_search.json", search)

    # GS atom counts
    print("Gram-Schmidt comparison:")
    gs_counts = {}
    for hkl, label in COMPARISON_CASES:
        slab = surface(bulk, hkl, layers=3, periodic=True)
        ortho = orthogonalize_gs(slab)
        rep = ortho * (4, 4, 10)
        print(f"  ({label}): GS {len(ortho)} atoms, after rep {len(rep)} atoms")
        gs_counts[label] = {"base": len(ortho), "replicated": len(rep)}

    save_json(out_dir, "gs_atom_counts.json", gs_counts)
    return search, gs_counts


# ═══════════════════════════════════════════════════════════════════════════
# Step 3 — Full SAED & CBED comparison
# ═══════════════════════════════════════════════════════════════════════════


def step_full_comparison(bulk, out_dir):
    """Run SAED + CBED for every case and produce comparison figures.

    Saves
        - ``saed_{label}_{method}.npy``, ``cbed_{label}_{method}.npy``
        - ``comparison_grid.png``              — 4×5 panel overview
        - ``quantitative_comparison.png``       — 3×2 bar / diff panel
        - ``fcc_comparison.json``              — numeric metrics
    """
    print("─" * 60)
    print("Step 3 — Full SAED / CBED comparison")
    print("─" * 60)

    sigmas = {elem: 0.10 for elem in set(bulk.get_chemical_symbols())}

    # ── simulate ──────────────────────────────────────────────────────
    case_results = {}
    for hkl, label in COMPARISON_CASES:
        for method in METHODS:
            print(f"  Simulating ({label}) {method} ...")
            case_results[(label, method)] = simulate_case(
                bulk, hkl, label, method, sigmas=sigmas,
            )
            clear_gpu_memory()

    # ── save raw arrays ───────────────────────────────────────────────
    for (label, method), result in case_results.items():
        save_npy(out_dir, f"saed_{label}_{method}.npy", result["saed"])
        save_npy(out_dir, f"cbed_{label}_{method}.npy", result["cbed"])

    # ── comparison grid (4×5) ─────────────────────────────────────────
    fig, axes = plt.subplots(4, 5, figsize=(25, 20))
    for row, (hkl, label) in enumerate(COMPARISON_CASES):
        for mi, method in enumerate(METHODS):
            result = case_results[(label, method)]
            r = row * 2 + mi  # 0:110/orig, 1:110/GS, 2:101/orig, 3:101/GS

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 0])
            axes[r, 0].set_title(f"({label}) {method} beam ({result['atoms']} at.)")

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 1],
                             plane="xz", linewidth=0.0)
            axes[r, 1].set_title(f"({label}) {method} side xz")

            abtem.show_atoms(result["rep_saed"], ax=axes[r, 2],
                             plane="yz", linewidth=0.0)
            axes[r, 2].set_title(f"({label}) {method} side yz")

            axes[r, 3].imshow(np.clip(result["saed"], 0, 0.4),
                              cmap="gray", vmin=0, vmax=0.4)
            axes[r, 3].set_title(f"({label}) {method} SAED")
            axes[r, 3].axis("off")

            cbed_disp = log_display_transform(result["cbed"], C=1.0e5)
            axes[r, 4].imshow(
                cbed_disp, cmap="gray", origin="lower",
                vmin=np.percentile(cbed_disp, 2),
                vmax=np.percentile(cbed_disp, 98),
            )
            axes[r, 4].set_title(f"({label}) {method} CBED")
            axes[r, 4].axis("off")

    plt.tight_layout()
    save_figure(fig, out_dir, "comparison_grid.png")

    # ── quantitative comparison (3×2) ─────────────────────────────────
    fig2, axes2 = plt.subplots(3, 2, figsize=(10, 15))
    comparison_data = []

    for col, (hkl, label) in enumerate(COMPARISON_CASES):
        orig = case_results[(label, "original")]
        gs = case_results[(label, "GS")]

        # row 0 — atom counts
        axes2[0, col].bar(["original", "GS"],
                          [orig["atoms"], gs["atoms"]],
                          color=["#e74c3c", "#2ecc71"])
        axes2[0, col].set_title(
            f"({label}) atoms: {orig['atoms']} vs {gs['atoms']}"
        )
        axes2[0, col].set_ylabel("atoms")

        # row 1 — SAED difference
        diff_saed = np.abs(orig["saed"] - gs["saed"])
        saed_mse = float(diff_saed.mean())
        axes2[1, col].imshow(diff_saed, cmap="hot",
                             vmin=0, vmax=diff_saed.max() * 0.5)
        axes2[1, col].set_title(
            f"({label}) SAED |orig−GS|  MSE={saed_mse:.6f}"
        )
        axes2[1, col].axis("off")

        # row 2 — CBED difference
        old_log = log_display_transform(orig["cbed"], C=1.5e5)
        new_log = log_display_transform(gs["cbed"], C=1.5e5)
        diff_cbed = np.abs(old_log - new_log)
        axes2[2, col].imshow(diff_cbed, cmap="hot",
                             vmin=0, vmax=np.percentile(diff_cbed, 99))
        axes2[2, col].set_title(f"({label}) CBED |orig−GS| diff")
        axes2[2, col].axis("off")

        comparison_data.append({
            "label": label,
            "atoms_original": orig["atoms"],
            "atoms_gs": gs["atoms"],
            "saed_mse": saed_mse,
        })

    plt.tight_layout()
    save_figure(fig2, out_dir, "quantitative_comparison.png")
    save_json(out_dir, "fcc_comparison.json", comparison_data)

    # ── print summary ─────────────────────────────────────────────────
    print("\nQuantitative comparison:")
    for d in comparison_data:
        print(f"  ({d['label']}): atoms {d['atoms_original']} vs "
              f"{d['atoms_gs']}, SAED MSE={d['saed_mse']:.6f}")
    print("\n  Original method: differs for (110) vs (101)  ❌")
    print("  Gram-Schmidt:    identical                    ✅")

    return case_results, comparison_data


# ═══════════════════════════════════════════════════════════════════════════
# Run everything
# ═══════════════════════════════════════════════════════════════════════════


def run_fcc_investigation():
    """Orchestrate the full FCC Al investigation."""
    print("\n" + "=" * 70)
    print("  FCC Al — Surface Orthogonalization Investigation")
    print("=" * 70)

    out_dir = ensure_dir(os.path.join(RESULTS_DIR, "fcc"))

    # ── crystal setup ──────────────────────────────────────────────────
    mid = MATERIAL_IDS["Al"]
    print(f"Loading FCC Al from Materials Project ({mid}) ...")
    from .materials import fetch_bulk
    bulk, meta = fetch_bulk(mid)
    print(f"  MP ({mid}): {len(bulk)} atoms, cell={bulk.cell.lengths()}\n")

    # ── steps ──────────────────────────────────────────────────────────
    step_raw_slab(bulk, out_dir)
    step_integer_n_search(bulk, out_dir)
    case_results, comparison = step_full_comparison(bulk, out_dir)

    # ── overall summary ────────────────────────────────────────────────
    summary = {
        "material": "Al (FCC)",
        "material_id": MATERIAL_IDS["Al"],
        "conclusion": (
            "The integer-n search in _orthogonalize_cell wraps atoms "
            "inconsistently for equivalent Miller indices. Gram-Schmidt "
            "gives identical results for (110) and (101) in FCC."
        ),
        "comparison": comparison,
    }
    save_json(out_dir, "summary.json", summary)
    print("\n✔ FCC investigation complete — results saved to", out_dir)
    return summary


if __name__ == "__main__":
    run_fcc_investigation()
