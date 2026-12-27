"""Regression check: current RAEO against the published 98-slab survey."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from ase.build import bulk, surface

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from revision.raeo import orthogonalize_raeo


def main():
    survey = json.loads(
        Path("revision/data/survey_abtem1100.json").read_text(encoding="utf-8")
    )
    hosts = {
        "Al": bulk("Al", "fcc", a=4.05, cubic=True),
        "Zn": bulk("Zn", "hcp", a=2.665, c=4.947),
    }
    comparisons = []
    for crystal, host in hosts.items():
        for record in survey["crystals"][crystal]:
            hkl = tuple(record["hkl"])
            raw = surface(host, hkl, layers=3, periodic=True)
            start = time.perf_counter()
            result = orthogonalize_raeo(raw.copy(), max_repetitions=5)
            bound = 5
            if result is None:
                result = orthogonalize_raeo(raw.copy(), max_repetitions=14)
                bound = 14
            old = record.get("raeo_n14") or record.get("raeo")
            if result is None:
                old_success = not (
                    record.get("raeo", {}).get("status") == "exact_integer_supercell"
                    or "raeo_n14" in record
                )
                comparison = {
                    "crystal": crystal,
                    "hkl": list(hkl),
                    "both_refused": bool(old_success),
                }
            else:
                old_index = old.get("index")
                old_atoms = old.get("n_atoms")
                old_matrix = old.get("matrix")
                comparison = {
                    "crystal": crystal,
                    "hkl": list(hkl),
                    "effective_bound": bound,
                    "index": result.index,
                    "n_atoms": len(result.atoms),
                    "matrix": list(result.matrix),
                    "matches_survey": bool(
                        old_index == result.index
                        and old_atoms == len(result.atoms)
                        and old_matrix is not None
                        and tuple(old_matrix) == tuple(result.matrix)
                    ),
                }
            comparison["seconds"] = time.perf_counter() - start
            comparisons.append(comparison)
    summary = {
        "source": "revision/data/survey_abtem1100.json",
        "n_slabs": len(comparisons),
        "n_mismatches": sum(
            1
            for c in comparisons
            if c.get("matches_survey") is False or c.get("both_refused") is False
        ),
        "comparisons": comparisons,
    }
    Path("revision/data/raeo_regression.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print("n", summary["n_slabs"], "mismatches", summary["n_mismatches"])


if __name__ == "__main__":
    main()
