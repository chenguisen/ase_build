"""Near-orthogonal numerical-noise test for abTEM and RAEO."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from ase.build import bulk, surface


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", default=None)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    if args.abtem_site:
        sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

    import abtem
    from revision.raeo import orthogonalize_raeo

    al = bulk("Al", "fcc", a=4.05, cubic=True)
    raw = surface(al, (1, 1, 0), layers=3, periodic=True)
    max_len = float(raw.cell.lengths().max())
    rho0 = len(raw) / abs(np.linalg.det(raw.cell))

    levels = [1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2]
    cases = {
        "b_x": lambda c, eps: c.__setitem__((1, 0), eps),
        "a_y": lambda c, eps: c.__setitem__((0, 1), eps),
        "both": lambda c, eps: (c.__setitem__((1, 0), eps), c.__setitem__((0, 1), eps)),
    }
    records = []
    for case, mutate in cases.items():
        for rel in levels:
            atoms = raw.copy()
            cell = atoms.cell.copy()
            mutate(cell, rel * max_len)
            atoms.set_cell(cell)
            rec = {"case": case, "relative_noise": rel}
            try:
                out = abtem.orthogonalize_cell(atoms.copy(), max_repetitions=5)
                if isinstance(out, tuple):
                    out = out[0]
                out_cell = np.asarray(out.cell, dtype=float)
                off = float(np.max(np.abs(out_cell - np.diag(np.diag(out_cell)))))
                rho = len(out) / abs(np.linalg.det(out_cell))
                rec["abtem"] = {
                    "status": "accepted",
                    "n_atoms": int(len(out)),
                    "off_diagonal": off,
                    "density_ratio": float(rho / rho0),
                }
            except Exception as exc:  # noqa: BLE001
                rec["abtem"] = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}

            r = orthogonalize_raeo(atoms.copy(), max_repetitions=5)
            if r is None:
                rec["raeo"] = {"status": "refused"}
            else:
                out_cell = np.asarray(r.atoms.cell, dtype=float)
                rho = len(r.atoms) / abs(np.linalg.det(out_cell))
                rec["raeo"] = {
                    "status": "accepted",
                    "n_atoms": int(len(r.atoms)),
                    "off_diagonal": float(r.orthogonality_error),
                    "density_ratio": float(rho / rho0),
                    "noise_cleaned": bool(r.noise_cleaned),
                }
            records.append(rec)
            print(
                case,
                f"{rel:.0e}",
                rec["abtem"]["status"],
                rec["abtem"].get("n_atoms"),
                rec["raeo"]["status"],
                rec["raeo"].get("noise_cleaned"),
                flush=True,
            )

    result = {
        "abtem_version": abtem.__version__,
        "parent": "Al (110), 12 atoms",
        "max_cell_length_A": max_len,
        "levels": levels,
        "cases": list(cases),
        "records": records,
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print("saved", args.out)


if __name__ == "__main__":
    main()
