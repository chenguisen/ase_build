"""Pre-rotation control experiment for the revised manuscript.

The abTEM tutorial suggests rotating a crystal before calling
``orthogonalize_cell``.  This script tests that route quantitatively on the
38 slabs that the default abTEM 1.0.11 call refuses or strains: 16 early-exit
slabs (8 Al, 8 Zn) and 22 strained Zn slabs.

For each slab, the RAEO integer pair (u, w) from the survey is used only to
choose a rigid in-plane rotation that places u on +x and w on +y.  The raw
``ase.build.surface`` slab is rotated by that angle and passed to
``abtem.orthogonalize_cell`` at two repetition bounds, N=5 and N=14.  The
returned cell is classified as

* ``exact``: orthogonal, integer transformation of the rotated parent,
  atom count = D * N_in, and density ratio 1;
* ``atom_loss``: orthogonal integer cell, but wrong atom count/density;
* ``strained``: orthogonal, but not an integer supercell of the rotated parent;
* ``returned_nonorthogonal`` or ``error`` for the remaining cases.

The "default" labels come from the abTEM 1.0.11 survey.  In abTEM 1.0.9 and
1.0.10 the 16 early-exit slabs are returned non-orthogonal and repaired by the
GS fallback, respectively, rather than refused.

Usage (from the repository root)::

    python revision/prerotation_test.py --out revision/data/prerotation_abtem111.json
    python revision/prerotation_test.py --abtem-site <site> --out revision/data/prerotation_abtem109.json
    python revision/prerotation_test.py --all-slabs --out revision/data/prerotation_all_abtem111.json
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from ase.build import bulk, surface

ROOT = Path(__file__).resolve().parents[1]


def classify(out, raw_rot, expected_atoms, expected_lengths):
    cell = np.asarray(out.cell, dtype=float)
    off = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))
    orth = off <= 1e-8 * max(1.0, float(np.max(np.abs(cell))))
    raw_cell = np.asarray(raw_rot.cell, dtype=float)
    tr = cell @ np.linalg.inv(raw_cell)
    resid = float(np.max(np.abs(tr - np.round(tr))))
    det = float(np.linalg.det(tr))
    vol = float(abs(np.linalg.det(cell)))
    raw_vol = float(abs(np.linalg.det(raw_cell)))
    dens = (len(out) / vol) / (len(raw_rot) / raw_vol)
    lengths = np.linalg.norm(cell, axis=1)
    integer = resid <= 1e-6 and abs(det - round(det)) < 1e-6
    count_ok = abs(len(out) - expected_atoms) < 0.5
    density_ok = abs(dens - 1.0) < 1e-6
    if not orth:
        status = "returned_nonorthogonal"
    elif integer and count_ok and density_ok:
        status = "exact"
    elif integer:
        status = "atom_loss"
    else:
        status = "strained"
    return {
        "status": status,
        "n_atoms": int(len(out)),
        "expected_atoms": int(round(expected_atoms)),
        "density_ratio": float(dens),
        "off_diagonal": off,
        "integer_residual": resid,
        "transform_det": det,
        "lengths": [float(x) for x in lengths],
        "expected_lengths": [float(x) for x in expected_lengths],
        "max_length_error": float(np.max(np.abs(lengths - np.asarray(expected_lengths)))),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--abtem-site", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument(
        "--all-slabs",
        action="store_true",
        help="run all 98 slabs instead of only the 38 default failures",
    )
    args = ap.parse_args()

    if args.abtem_site:
        sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(ROOT))
    import abtem

    survey109 = json.load(open(ROOT / "revision/data/survey_abtem109.json", encoding="utf-8"))
    survey111 = json.load(open(ROOT / "revision/data/survey_abtem111.json", encoding="utf-8"))
    rawdata = survey109["crystals"]
    status111 = survey111["crystals"]
    structures = {
        "Al": bulk("Al", "fcc", a=4.05, cubic=True),
        "Zn": bulk("Zn", "hcp", a=2.665, c=4.947),
    }

    records = []
    for cry, host in structures.items():
        for rec109 in rawdata[cry]:
            hkl = rec109["hkl"]
            rec111 = next(r for r in status111[cry] if r["hkl"] == hkl)
            st111 = rec111["abtem"]["status"]
            if not args.all_slabs and st111 not in ("error", "strained", "strained_or_atom_loss"):
                continue
            if st111 == "error":
                group = "early_exit"
            elif st111 in ("strained", "strained_or_atom_loss"):
                group = "strained"
            else:
                group = "default_exact"

            if rec109.get("raeo", {}).get("status") == "exact_integer_supercell":
                matrix = rec109["raeo"]["matrix"]
                n_raeo = rec109["raeo"]["n_atoms"]
                pair_bound = 5
            elif "raeo_n14" in rec109:
                matrix = rec109["raeo_n14"]["matrix"]
                n_raeo = rec109["raeo_n14"]["n_atoms"]
                pair_bound = 14
            else:
                raise RuntimeError(f"no RAEO pair for {cry} {hkl}")

            raw = surface(host, hkl, layers=3, periodic=True)
            a, b = np.asarray(raw.cell, dtype=float)[:2]
            p, q, r, s = matrix
            u = p * a + q * b
            w = r * a + s * b
            angle = -float(np.degrees(np.arctan2(u[1], u[0])))
            raw_rot = raw.copy()
            raw_rot.rotate(angle, "z", rotate_cell=True, center=(0, 0, 0))
            u_rot = p * np.asarray(raw_rot.cell[0]) + q * np.asarray(raw_rot.cell[1])
            w_rot = r * np.asarray(raw_rot.cell[0]) + s * np.asarray(raw_rot.cell[1])
            expected_lengths = [
                float(np.linalg.norm(u)),
                float(np.linalg.norm(w)),
                float(abs(raw.cell[2, 2])),
            ]

            for N in (5, 14):
                entry = {
                    "crystal": cry,
                    "hkl": hkl,
                    "group": group,
                    "default_status_111": st111,
                    "matrix": matrix,
                    "angle_deg": angle,
                    "raeo_n_atoms": n_raeo,
                    "raeo_pair_bound": pair_bound,
                    "max_repetitions": N,
                    "u_after_rotation": [float(x) for x in u_rot],
                    "w_after_rotation": [float(x) for x in w_rot],
                }
                try:
                    out = abtem.orthogonalize_cell(raw_rot.copy(), max_repetitions=N)
                    if isinstance(out, tuple):
                        out = out[0]
                    entry.update(classify(out, raw_rot, n_raeo, expected_lengths))
                except Exception as exc:  # noqa: BLE001
                    entry.update({"status": "error", "error": f"{type(exc).__name__}: {exc}"})
                records.append(entry)
                print(
                    cry, hkl, group, "N=", N, "->", entry["status"],
                    "atoms=", entry.get("n_atoms"),
                    "dens=", round(entry.get("density_ratio", float("nan")), 6),
                )

    groups = ("early_exit", "strained", "default_exact") if args.all_slabs else ("early_exit", "strained")
    summary = {}
    for N in (5, 14):
        summary[str(N)] = {}
        for group in groups:
            rs = [r for r in records if r["group"] == group and r["max_repetitions"] == N]
            summary[str(N)][group] = dict(Counter(r["status"] for r in rs))

    payload = {
        "abtem_version": abtem.__version__,
        "experiment": "rotate raw slab by RAEO angle, then call abtem.orthogonalize_cell",
        "all_slabs": bool(args.all_slabs),
        "n_records": len(records),
        "summary": summary,
        "records": records,
    }
    outpath = Path(args.out)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    json.dump(payload, open(outpath, "w", encoding="utf-8"), indent=2)
    print("saved", outpath, "abtem", abtem.__version__)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
