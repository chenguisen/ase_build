"""Summarize the extended RAEO robustness survey."""

from __future__ import annotations

import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


LABELS = {
    "Al_fcc": "Al (fcc)",
    "Cu_fcc": "Cu (fcc)",
    "Fe_bcc": "Fe (bcc)",
    "W_bcc": "W (bcc)",
    "Si_diamond": "Si (diamond)",
    "Ge_diamond": "Ge (diamond)",
    "GaAs_zincblende": "GaAs (zincblende)",
    "ZnS_zincblende": "ZnS (zincblende)",
    "NaCl_rocksalt": "NaCl (rocksalt)",
    "MgO_rocksalt": "MgO (rocksalt)",
    "CaF2_fluorite": "CaF2 (fluorite)",
    "CeO2_fluorite": "CeO2 (fluorite)",
    "CsCl_cesiumchloride": "CsCl (CsCl-type)",
    "SrTiO3_perovskite": "SrTiO3 (perovskite)",
    "Mg_hcp": "Mg (hcp)",
    "Ti_hcp": "Ti (hcp)",
    "Zn_hcp": "Zn (hcp)",
    "ZnO_wurtzite": "ZnO (wurtzite)",
    "GaN_wurtzite": "GaN (wurtzite)",
    "Sn_bct": "beta-Sn (bct)",
    "TiO2_rutile": "TiO2 (rutile)",
    "Bi_rhomb": "Bi (A7, rhombohedral)",
    "P_orth_model": "P orthorhombic (P1 model)",
    "P_monoclinic_model": "P monoclinic (P1 model)",
    "P_triclinic_model": "P triclinic (P1 model)",
}


def load(path="revision/data/raeo_robustness.json"):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def counts(records):
    n = len(records)
    exact5 = sum(1 for r in records if r.get("status") == "exact" and r.get("effective_bound") == 5)
    exact14 = sum(1 for r in records if r.get("status") == "exact" and r.get("effective_bound") == 14)
    exact20 = sum(1 for r in records if r.get("status") == "exact" and r.get("effective_bound") == 20)
    refused = sum(1 for r in records if str(r.get("status", "")).startswith("refused"))
    errors = n - exact5 - exact14 - exact20 - refused
    return {
        "n": n,
        "exact_at_5": exact5,
        "fallback_at_14": exact14,
        "fallback_at_20": exact20,
        "exact_within_14": exact5 + exact14,
        "exact_within_20": exact5 + exact14 + exact20,
        "refused": refused,
        "errors": errors,
    }


def stats(records):
    exact = [r for r in records if r.get("status") == "exact"]
    idx = [r["effective"]["index"] for r in exact]
    atoms = [r["effective"]["n_atoms"] for r in exact]
    times = [r["raeo_seconds"] for r in records if "raeo_seconds" in r]
    return {
        "median_index": float(np.median(idx)) if idx else None,
        "p95_index": float(np.percentile(idx, 95)) if idx else None,
        "max_index": int(max(idx)) if idx else None,
        "median_atoms": float(np.median(atoms)) if atoms else None,
        "max_atoms": int(max(atoms)) if atoms else None,
        "median_seconds": float(np.median(times)) if times else None,
        "p95_seconds": float(np.percentile(times, 95)) if times else None,
        "max_seconds": float(max(times)) if times else None,
        "sum_seconds": float(sum(times)) if times else None,
    }


def structure_table(records, structures):
    grouped = defaultdict(list)
    for r in records:
        grouped[r["structure"]].append(r)
    out = []
    order = list(structures)
    for name in order:
        rs = grouped.get(name, [])
        if not rs:
            continue
        c = counts(rs)
        s = stats(rs)
        meta = structures[name]
        out.append({"structure": name, "label": LABELS.get(name, name), **meta, **c, **s})
    return out


def main():
    data = load()
    meta = data["metadata"]
    records = data["records"]
    structures = meta["structures"]
    suites = {
        s: [r for r in records if r["suite"] == s]
        for s in ("breadth", "highindex", "rotation")
    }
    # Unique breadth + high-index slabs: high-index records supersede the
    # duplicate low-index records for the twelve structures in that suite.
    unique = {}
    for r in suites["breadth"]:
        unique[(r["structure"], tuple(r["hkl"]))] = r
    for r in suites["highindex"]:
        unique[(r["structure"], tuple(r["hkl"]))] = r
    unique_records = list(unique.values())

    out = {
        "metadata": meta,
        "overall": {
            "breadth": counts(suites["breadth"]),
            "highindex": counts(suites["highindex"]),
            "unique_total": counts(unique_records),
            "breadth_stats": stats(suites["breadth"]),
            "highindex_stats": stats(suites["highindex"]),
            "unique_stats": stats(unique_records),
        },
        "by_structure_breadth": structure_table(suites["breadth"], structures),
        "by_structure_highindex": structure_table(suites["highindex"], structures),
        "by_system_breadth": {},
        "by_type_breadth": {},
        "by_system_unique": {},
        "by_type_unique": {},
        "certificates": {
            "exact_records": sum(1 for r in records if r.get("status") == "exact"),
            "all_exact_certificates_ok": all(
                r.get("certificate_ok") for r in records if r.get("status") == "exact"
            ),
            "noise_cleaned": sum(
                1 for r in records if r.get("status") == "exact" and r["effective"].get("noise_cleaned")
            ),
        },
        "failures": {},
    }
    for key, subset in (("breadth", suites["breadth"]), ("unique", unique_records)):
        by_system = defaultdict(list)
        by_type = defaultdict(list)
        for r in subset:
            m = structures[r["structure"]]
            by_system[m["system"]].append(r)
            by_type[m["type"]].append(r)
        out[f"by_system_{key}"] = {
            k: counts(v) for k, v in sorted(by_system.items())
        }
        out[f"by_type_{key}"] = {
            k: counts(v) for k, v in sorted(by_type.items())
        }

    # Refusals and non-exact records.  For the synthetic P1 models these are
    # the expected consequence of an oblique lattice with no orthogonal
    # integer pair within the search bound.
    for key, subset in (("breadth", suites["breadth"]), ("highindex", suites["highindex"])):
        fails = [r for r in subset if r.get("status") != "exact"]
        out["failures"][key] = [
            {
                "structure": r["structure"],
                "hkl": r["hkl"],
                "status": r["status"],
                "raw_n_atoms": r.get("raw_n_atoms"),
                "geometry": r.get("geometry"),
                "last_bound": max(a["bound"] for a in r.get("attempts", [])) if r.get("attempts") else None,
                "error": r.get("error"),
            }
            for r in fails
        ]

    # Rotation invariance at N=14, compared with the unrotated breadth record.
    baseline = {
        (r["structure"], tuple(r["hkl"])): r for r in suites["breadth"]
    }
    rot = {
        "n": len(suites["rotation"]),
        "both_exact_same_index": 0,
        "both_exact_different_index": 0,
        "baseline_exact_rotated_refused": 0,
        "baseline_refused_rotated_exact": 0,
        "both_refused": 0,
        "baseline_requires_n20": 0,
        "index_mismatches": [],
        "violations": [],
        "flipped_b": 0,
    }
    rot_by = defaultdict(
        lambda: {
            "n": 0,
            "both_exact_same_index": 0,
            "both_exact_different_index": 0,
            "baseline_exact_rotated_refused": 0,
            "baseline_refused_rotated_exact": 0,
            "both_refused": 0,
            "baseline_requires_n20": 0,
            "flipped_b": 0,
        }
    )
    for r in suites["rotation"]:
        key = (r["structure"], tuple(r["hkl"]))
        b = baseline.get(key)
        if b is None:
            continue
        rs = rot_by[r["structure"]]
        rs["n"] += 1
        b_exact14 = b.get("status") == "exact" and b.get("effective_bound", 99) <= 14
        r_exact = r.get("status") == "exact"
        if b.get("status") == "exact" and b.get("effective_bound") == 20:
            rot["baseline_requires_n20"] += 1
            rs["baseline_requires_n20"] += 1
        if r.get("flipped_b"):
            rot["flipped_b"] += 1
            rs["flipped_b"] += 1
        if b_exact14 and r_exact:
            if b["effective"]["index"] == r["effective"]["index"]:
                rot["both_exact_same_index"] += 1
                rs["both_exact_same_index"] += 1
            else:
                rot["both_exact_different_index"] += 1
                rs["both_exact_different_index"] += 1
                rot["index_mismatches"].append(
                    {
                        "structure": r["structure"],
                        "hkl": r["hkl"],
                        "angle": r["angle_deg"],
                        "baseline_index": b["effective"]["index"],
                        "rotated_index": r["effective"]["index"],
                    }
                )
        elif b_exact14 and not r_exact:
            rot["baseline_exact_rotated_refused"] += 1
            rs["baseline_exact_rotated_refused"] += 1
            rot["violations"].append(
                {
                    "structure": r["structure"],
                    "hkl": r["hkl"],
                    "angle": r["angle_deg"],
                    "baseline_index": b["effective"]["index"],
                    "rotated_status": r.get("status"),
                }
            )
        elif not b_exact14 and r_exact:
            rot["baseline_refused_rotated_exact"] += 1
            rs["baseline_refused_rotated_exact"] += 1
        else:
            rot["both_refused"] += 1
            rs["both_refused"] += 1
    out["rotation"] = rot
    out["rotation_by_structure"] = dict(rot_by)

    # Representative synthetic cases.
    out["synthetic_examples"] = {}
    for name in ("P_orth_model", "P_monoclinic_model", "P_triclinic_model"):
        examples = []
        for r in suites["breadth"]:
            if r["structure"] == name and tuple(r["hkl"]) in {(1, 1, 1), (2, 1, 1), (1, 0, 0), (0, 0, 1), (2, 1, 0)}:
                examples.append(
                    {
                        "hkl": r["hkl"],
                        "status": r["status"],
                        "effective_bound": r.get("effective_bound"),
                        "index": r["effective"].get("index") if r.get("status") == "exact" else None,
                        "atoms": r["effective"].get("n_atoms") if r.get("status") == "exact" else None,
                        "geometry": r.get("geometry"),
                    }
                )
        out["synthetic_examples"][name] = examples

    # Index distribution.
    dist = Counter(r["effective"]["index"] for r in unique_records if r.get("status") == "exact")
    out["index_distribution"] = {
        "1": dist.get(1, 0),
        "2": dist.get(2, 0),
        "3": dist.get(3, 0),
        "4-5": sum(v for k, v in dist.items() if 4 <= k <= 5),
        "6-10": sum(v for k, v in dist.items() if 6 <= k <= 10),
        "11-20": sum(v for k, v in dist.items() if 11 <= k <= 20),
        ">20": sum(v for k, v in dist.items() if k > 20),
        "max": max(dist) if dist else None,
    }

    Path("revision/data/raeo_robustness_summary.json").write_text(
        json.dumps(out, indent=2), encoding="utf-8"
    )
    print(json.dumps({k: out[k] for k in ("overall", "certificates", "rotation", "index_distribution")}, indent=2))
    print("failures breadth", len(out["failures"]["breadth"]), "highindex", len(out["failures"]["highindex"]))
    print("saved revision/data/raeo_robustness_summary.json")


if __name__ == "__main__":
    main()
