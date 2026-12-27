"""Test RAEO at a larger bound on slabs refused at N<=20."""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ase.build import surface

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from revision.broad_robustness import build_host
from revision.raeo import orthogonalize_raeo


def run_case(case):
    name, hkl, bound = case
    raw = surface(build_host(name), tuple(hkl), layers=3, periodic=True)
    start = time.perf_counter()
    result = orthogonalize_raeo(raw.copy(), max_repetitions=bound)
    return {
        "structure": name,
        "hkl": list(hkl),
        "bound": bound,
        "result": None
        if result is None
        else {
            "index": result.index,
            "n_atoms": len(result.atoms),
            "matrix": list(result.matrix),
            "orthogonality_error": result.orthogonality_error,
        },
        "seconds": time.perf_counter() - start,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--family", choices=("real", "synthetic", "all"), default="all")
    parser.add_argument("--bound", type=int, default=30)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    summary = json.loads(
        Path("revision/data/raeo_robustness_summary.json").read_text(encoding="utf-8")
    )
    failures = []
    for suite in ("breadth", "highindex"):
        for f in summary["failures"][suite]:
            family = summary["metadata"]["structures"][f["structure"]]["family"]
            if args.family == "all" or family == args.family:
                failures.append((f["structure"], tuple(f["hkl"]), args.bound))
    start = time.time()
    records = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, rec in enumerate(pool.map(run_case, failures), 1):
            records.append(rec)
            if i % 10 == 0 or i == len(failures):
                print(f"{i}/{len(failures)} elapsed {time.time()-start:.1f}s", flush=True)
    exact = sum(1 for r in records if r["result"] is not None)
    Path(args.out).write_text(
        json.dumps(
            {
                "bound": args.bound,
                "family": args.family,
                "n": len(records),
                "exact": exact,
                "refused": len(records) - exact,
                "elapsed_s": time.time() - start,
                "records": records,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print("saved", args.out, "exact", exact, "refused", len(records) - exact)


if __name__ == "__main__":
    main()
