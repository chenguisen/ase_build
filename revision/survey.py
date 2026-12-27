"""Structural audit of low-index slabs under abTEM and RAEO."""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from ase.build import bulk, surface


def canonical_indices(max_index: int = 2):
    result = []
    for h in range(-max_index, max_index + 1):
        for k in range(-max_index, max_index + 1):
            for l in range(-max_index, max_index + 1):
                if (h, k, l) == (0, 0, 0):
                    continue
                if math.gcd(math.gcd(abs(h), abs(k)), abs(l)) != 1:
                    continue
                for value in (h, k, l):
                    if value != 0:
                        if value > 0:
                            result.append((h, k, l))
                        break
    return result


def metrics(atoms, raw):
    cell = np.asarray(atoms.cell, dtype=float)
    raw_cell = np.asarray(raw.cell, dtype=float)
    off = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))
    volume = float(abs(np.linalg.det(cell)))
    raw_volume = float(abs(np.linalg.det(raw_cell)))
    transform = cell @ np.linalg.inv(raw_cell)
    resid = float(np.max(np.abs(transform - np.round(transform))))
    det = float(np.linalg.det(transform))
    return {
        "n_atoms": int(len(atoms)),
        "volume": volume,
        "density": float(len(atoms) / volume) if volume else None,
        "raw_density": float(len(raw) / raw_volume),
        "density_ratio": float((len(atoms) / volume) / (len(raw) / raw_volume)) if volume else None,
        "off_diagonal": off,
        "orthogonal": bool(off <= 1e-8 * max(1.0, float(np.max(np.abs(cell))))),
        "transform": np.round(transform, 6).tolist(),
        "transform_det": det,
        "integer_residual": resid,
        "atom_count_expected": float(det * len(raw)),
    }


def integer_cut_index(m):
    """Integer supercell index used by abTEM's cut, ignoring affine strain."""
    transform = np.asarray(m["transform"], dtype=float)
    return int(round(abs(float(np.linalg.det(np.round(transform))))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", default=None, help="directory prepended before importing abtem")
    parser.add_argument("--out", required=True)
    parser.add_argument("--max-repetitions", type=int, default=5)
    args = parser.parse_args()

    if args.abtem_site:
        sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

    import abtem
    from revision.raeo import gs_coefficient, gs_is_lattice_basis, orthogonalize_raeo

    structures = {
        "Al": bulk("Al", "fcc", a=4.05, cubic=True),
        "Zn": bulk("Zn", "hcp", a=2.665, c=4.947),
    }
    result = {
        "abtem_version": abtem.__version__,
        "max_repetitions": args.max_repetitions,
        "crystals": {},
    }
    start = time.time()
    for name, host in structures.items():
        records = []
        for hkl in canonical_indices():
            rec = {"hkl": list(hkl)}
            try:
                raw = surface(host, hkl, layers=3, periodic=True)
                rec["raw"] = metrics(raw, raw)
                rec["raw"].pop("transform")
                raw = raw.copy()
                rec["alpha_gs"] = gs_coefficient(raw)
                rec["gs_valid"] = gs_is_lattice_basis(raw)
                try:
                    out = abtem.orthogonalize_cell(raw.copy(), max_repetitions=args.max_repetitions)
                    if isinstance(out, tuple):
                        out = out[0]
                    m = metrics(out, raw)
                    if not m["orthogonal"]:
                        m["status"] = "returned_nonorthogonal"
                    elif m["integer_residual"] <= 1e-6 and abs(m["n_atoms"] - m["atom_count_expected"]) < 0.5:
                        m["status"] = "exact_integer_supercell"
                    else:
                        # A strained result still has an integer cut index.  Compare the
                        # returned atom count with that integer cut, not with det(A),
                        # which is non-integer under strain.  A count shortfall is atom
                        # loss, not strain.
                        cut_index = integer_cut_index(m)
                        expected_cut = cut_index * len(raw)
                        m["integer_cut_index"] = cut_index
                        m["integer_cut_expected_atoms"] = expected_cut
                        if abs(m["n_atoms"] - expected_cut) > 0.5:
                            m["status"] = "orthogonal_atom_loss"
                        else:
                            m["status"] = "strained"
                    rec["abtem"] = m
                except Exception as exc:  # noqa: BLE001
                    rec["abtem"] = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}

                r = orthogonalize_raeo(raw.copy(), max_repetitions=args.max_repetitions)
                if r is None:
                    rec["raeo"] = {"status": "no_exact_pair_within_bound"}
                    r14 = orthogonalize_raeo(raw.copy(), max_repetitions=14)
                    if r14 is not None:
                        rec["raeo_n14"] = {
                            "index": r14.index,
                            "n_atoms": len(r14.atoms),
                            "a_length": r14.a_length,
                            "b_length": r14.b_length,
                            "matrix": r14.matrix,
                        }
                else:
                    rec["raeo"] = {
                        "status": "exact_integer_supercell",
                        "index": r.index,
                        "n_atoms": len(r.atoms),
                        "a_length": r.a_length,
                        "b_length": r.b_length,
                        "matrix": r.matrix,
                        "orthogonality_error": r.orthogonality_error,
                        "noise_cleaned": r.noise_cleaned,
                    }
            except Exception as exc:  # noqa: BLE001
                rec["error"] = f"{type(exc).__name__}: {exc}"
            records.append(rec)
            print(
                name,
                hkl,
                rec.get("abtem", {}).get("status"),
                rec.get("raeo", {}).get("status"),
                flush=True,
            )
        result["crystals"][name] = records
    result["elapsed_s"] = time.time() - start
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print("saved", args.out, "elapsed", round(result["elapsed_s"], 1))


if __name__ == "__main__":
    main()
