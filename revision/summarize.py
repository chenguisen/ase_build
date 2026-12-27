"""Aggregate the structural survey into the numbers quoted in the paper."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path


def load(version):
    return json.loads(Path(f"revision/data/survey_abtem{version}.json").read_text())


def counts(data):
    out = {}
    for crystal, records in data["crystals"].items():
        counter = Counter()
        for record in records:
            status = record.get("abtem", {}).get("status", "error")
            if status == "exact_integer_supercell":
                counter["exact"] += 1
            elif status == "returned_nonorthogonal":
                counter["nonorthogonal"] += 1
            elif status == "error":
                counter["error"] += 1
            elif status == "strained":
                counter["strained"] += 1
            elif status == "orthogonal_atom_loss":
                counter["atom_loss"] += 1
            elif status == "strained_or_atom_loss":
                counter["strained"] += 1
            else:
                counter[status] += 1
        out[crystal] = dict(counter)
    return out


def key_cases(data):
    wanted = {
        "Al": [(1, 1, 0), (1, 0, 1), (1, 1, 2), (1, 2, 1), (2, 1, 1)],
        "Zn": [(1, 1, 0), (1, 0, 0), (0, 0, 1), (1, 0, 1), (1, 1, 2), (2, 1, 1)],
    }
    rows = []
    for crystal, hkls in wanted.items():
        records = {tuple(r["hkl"]): r for r in data["crystals"][crystal]}
        for hkl in hkls:
            r = records[hkl]
            ab = r.get("abtem", {})
            ra = r.get("raeo", {})
            rows.append(
                {
                    "crystal": crystal,
                    "hkl": list(hkl),
                    "raw_atoms": r["raw"]["n_atoms"],
                    "alpha_gs": r["alpha_gs"],
                    "gs_valid": r["gs_valid"],
                    "abtem_status": ab.get("status"),
                    "abtem_atoms": ab.get("n_atoms"),
                    "abtem_density_ratio": ab.get("density_ratio"),
                    "abtem_integer_residual": ab.get("integer_residual"),
                    "raeo_status": ra.get("status"),
                    "raeo_index": ra.get("index"),
                    "raeo_atoms": ra.get("n_atoms"),
                    "raeo_matrix": ra.get("matrix"),
                    "raeo_lengths": [ra.get("a_length"), ra.get("b_length")],
                    "raeo_n14": r.get("raeo_n14"),
                }
            )
    return rows


def main():
    versions = {
        "1.0.9": load("109"),
        "1.0.10": load("110"),
        "1.0.11": load("111"),
        "1.0.12": load("112"),
        "1.1.0": load("1100"),
    }
    summary = {"counts": {}, "key_cases": []}
    for version, data in versions.items():
        summary["counts"][version] = counts(data)

    # Table 2 of the manuscript reports the current release (1.1.0).  Keep a
    # separate historical extract so the earlier 1.0.9 statuses remain auditable.
    summary["key_cases"] = key_cases(versions["1.1.0"])
    summary["historical_key_cases_109"] = key_cases(versions["1.0.9"])

    data = versions["1.0.9"]
    z = data["crystals"]["Zn"]
    summary["strained_zn"] = [
        {
            "hkl": r["hkl"],
            "atoms": r["abtem"]["n_atoms"],
            "density_ratio": r["abtem"]["density_ratio"],
            "integer_residual": r["abtem"]["integer_residual"],
            "kind": "strained",
        }
        for r in z
        if r.get("abtem", {}).get("status") == "strained"
    ]
    summary["atom_loss_zn"] = [
        {
            "hkl": r["hkl"],
            "atoms": r["abtem"]["n_atoms"],
            "density_ratio": r["abtem"]["density_ratio"],
            "integer_residual": r["abtem"]["integer_residual"],
            "kind": "atom_loss",
        }
        for r in z
        if r.get("abtem", {}).get("status") == "orthogonal_atom_loss"
    ]
    summary["nonexact_zn"] = summary["strained_zn"] + summary["atom_loss_zn"]

    # Current-release (1.1.0) non-exact Zn cells.  Kept separate from the
    # historical 1.0.9 lists above so that current comparisons can be rebuilt
    # without losing the release-history record.
    z_latest = versions["1.1.0"]["crystals"]["Zn"]
    summary["latest_version"] = "1.1.0"
    summary["latest_strained_zn"] = [
        {
            "hkl": r["hkl"],
            "atoms": r["abtem"]["n_atoms"],
            "density_ratio": r["abtem"]["density_ratio"],
            "integer_residual": r["abtem"]["integer_residual"],
            "kind": "strained",
        }
        for r in z_latest
        if r.get("abtem", {}).get("status") == "strained"
    ]
    summary["latest_atom_loss_zn"] = [
        {
            "hkl": r["hkl"],
            "atoms": r["abtem"]["n_atoms"],
            "density_ratio": r["abtem"]["density_ratio"],
            "integer_residual": r["abtem"]["integer_residual"],
            "kind": "atom_loss",
        }
        for r in z_latest
        if r.get("abtem", {}).get("status") == "orthogonal_atom_loss"
    ]
    summary["latest_nonexact_zn"] = (
        summary["latest_strained_zn"] + summary["latest_atom_loss_zn"]
    )
    summary["raeo_totals"] = {
        "exact_at_n5": sum(
            1
            for crystal in data["crystals"].values()
            for r in crystal
            if r.get("raeo", {}).get("status") == "exact_integer_supercell"
        ),
        "exact_at_n14": sum(
            1
            for crystal in data["crystals"].values()
            for r in crystal
            if r.get("raeo", {}).get("status") == "exact_integer_supercell"
            or "raeo_n14" in r
        ),
        "total": sum(len(crystal) for crystal in data["crystals"].values()),
    }
    Path("revision/data/summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary["counts"], indent=2))
    print(json.dumps(summary["raeo_totals"], indent=2))
    print("saved revision/data/summary.json")


if __name__ == "__main__":
    main()
