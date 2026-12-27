"""Check whether abTEM 1.1.0 can handle slabs refused by RAEO.

For each RAEO refusal in the extended robustness survey, build the same raw
slab and call abTEM's ``orthogonalize_cell`` at N=5, then (if needed) N=14
and N=20.  Classify the return as exact, strained, atom-loss, non-orthogonal
or error.  This distinguishes "abTEM returns a cell" from "abTEM finds an
exact cell".
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from ase.build import surface

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from revision.broad_robustness import build_host
from revision.survey import integer_cut_index, metrics


def classify(atoms, raw):
    m = metrics(atoms, raw)
    if not m["orthogonal"]:
        status = "nonorthogonal"
    elif (
        m["integer_residual"] <= 1e-6
        and abs(m["n_atoms"] - m["atom_count_expected"]) < 0.5
    ):
        status = "exact_integer_supercell"
    else:
        cut = integer_cut_index(m)
        expected = cut * len(raw)
        if abs(m["n_atoms"] - expected) > 0.5:
            status = "orthogonal_atom_loss"
        else:
            status = "strained"
        m["integer_cut_index"] = cut
        m["integer_cut_expected_atoms"] = expected
    m["status"] = status
    return m


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", default=".envs/abtem1100")
    parser.add_argument("--out", default="revision/data/abtem_on_raeo_failures.json")
    args = parser.parse_args()
    sys.path.insert(0, str(Path(args.abtem_site)))
    import abtem

    summary = json.loads(
        Path("revision/data/raeo_robustness_summary.json").read_text(encoding="utf-8")
    )
    metadata = summary["metadata"]
    failures = []
    for suite in ("breadth", "highindex"):
        for f in summary["failures"][suite]:
            failures.append(
                {
                    "suite": suite,
                    "structure": f["structure"],
                    "hkl": f["hkl"],
                    "family": metadata["structures"][f["structure"]]["family"],
                    "system": metadata["structures"][f["structure"]]["system"],
                    "raeo_status": f["status"],
                }
            )

    records = []
    start = time.time()
    for i, f in enumerate(failures, 1):
        host = build_host(f["structure"])
        raw = surface(host, tuple(f["hkl"]), layers=3, periodic=True)
        attempts = []
        for bound in (5, 14, 20, 30, 40, 50):
            t0 = time.perf_counter()
            try:
                out = abtem.orthogonalize_cell(
                    raw.copy(), max_repetitions=bound
                )
                if isinstance(out, tuple):
                    out = out[0]
                m = classify(out, raw)
                rec = {
                    "bound": bound,
                    "status": m["status"],
                    "n_atoms": m["n_atoms"],
                    "density_ratio": m["density_ratio"],
                    "integer_residual": m["integer_residual"],
                    "off_diagonal": m["off_diagonal"],
                    "transform_det": m["transform_det"],
                    "seconds": time.perf_counter() - t0,
                    "effective": bool(m["status"] == "exact_integer_supercell"),
                }
            except Exception as exc:  # noqa: BLE001
                rec = {
                    "bound": bound,
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                    "seconds": time.perf_counter() - t0,
                    "effective": False,
                }
            attempts.append(rec)
            if rec["effective"]:
                break
        exact = next((a for a in attempts if a["effective"]), None)
        records.append(
            {
                **f,
                "raw_n_atoms": len(raw),
                "attempts": attempts,
                "abtem_exact_bound": exact["bound"] if exact else None,
                "abtem_default_status": attempts[0]["status"],
                "abtem_final_status": attempts[-1]["status"],
            }
        )
        if i % 20 == 0 or i == len(failures):
            print(f"{i}/{len(failures)} elapsed {time.time()-start:.1f}s", flush=True)

    out = {
        "abtem_version": abtem.__version__,
        "source": "revision/data/raeo_robustness_summary.json failures",
        "n": len(records),
        "elapsed_s": time.time() - start,
        "records": records,
    }
    Path(args.out).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("saved", len(records), "elapsed", round(out["elapsed_s"], 1))


if __name__ == "__main__":
    main()
