"""Extended robustness survey of RAEO across crystal structures.

The survey is deliberately broader than the Al/Zn audit reported in the
manuscript.  It covers

* 22 real crystals across fcc, bcc, hcp, diamond, zincblende, rocksalt,
  fluorite, caesium-chloride, perovskite, bct, rutile and A7 structure types;
* three one-atom P1 model lattices (orthorhombic, monoclinic, triclinic) as
  low-symmetry stress cases;
* all canonical orientations with |h|,|k|,|l| <= 2 (49 per structure);
* an additional |h|,|k|,|l| <= 3 suite (145 orientations) for twelve
  representative real crystals;
* in-plane rotation invariance checks at 17 and 43 degrees.

Every RAEO return is checked against the integer-matrix, atom-count, volume
and density invariants.  Refusals are the documented RAEO outcome when no
exact orthogonal pair is found; exceptions are recorded separately.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk, surface

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from revision.raeo import (
    gs_coefficient,
    gs_is_lattice_basis,
    orthogonalize_raeo,
    slab_gauge_error,
)
from revision.survey import canonical_indices


# name: (crystal system, structure type, family)
STRUCTURES = {
    "Al_fcc": ("cubic", "fcc", "real"),
    "Cu_fcc": ("cubic", "fcc", "real"),
    "Fe_bcc": ("cubic", "bcc", "real"),
    "W_bcc": ("cubic", "bcc", "real"),
    "Si_diamond": ("cubic", "diamond", "real"),
    "Ge_diamond": ("cubic", "diamond", "real"),
    "GaAs_zincblende": ("cubic", "zincblende", "real"),
    "ZnS_zincblende": ("cubic", "zincblende", "real"),
    "NaCl_rocksalt": ("cubic", "rocksalt", "real"),
    "MgO_rocksalt": ("cubic", "rocksalt", "real"),
    "CaF2_fluorite": ("cubic", "fluorite", "real"),
    "CeO2_fluorite": ("cubic", "fluorite", "real"),
    "CsCl_cesiumchloride": ("cubic", "cesiumchloride", "real"),
    "SrTiO3_perovskite": ("cubic", "perovskite", "real"),
    "Mg_hcp": ("hexagonal", "hcp", "real"),
    "Ti_hcp": ("hexagonal", "hcp", "real"),
    "Zn_hcp": ("hexagonal", "hcp", "real"),
    "ZnO_wurtzite": ("hexagonal", "wurtzite", "real"),
    "GaN_wurtzite": ("hexagonal", "wurtzite", "real"),
    "Sn_bct": ("tetragonal", "bct", "real"),
    "TiO2_rutile": ("tetragonal", "rutile", "real"),
    "Bi_rhomb": ("rhombohedral", "A7", "real"),
    "P_orth_model": ("orthorhombic", "P1 model", "synthetic"),
    "P_monoclinic_model": ("monoclinic", "P1 model", "synthetic"),
    "P_triclinic_model": ("triclinic", "P1 model", "synthetic"),
}

HIGH_INDEX_STRUCTURES = [
    "Al_fcc",
    "Fe_bcc",
    "Si_diamond",
    "GaAs_zincblende",
    "NaCl_rocksalt",
    "CaF2_fluorite",
    "SrTiO3_perovskite",
    "Mg_hcp",
    "ZnO_wurtzite",
    "Sn_bct",
    "TiO2_rutile",
    "Bi_rhomb",
]

ROTATION_STRUCTURES = [
    "Al_fcc",
    "Fe_bcc",
    "Si_diamond",
    "Mg_hcp",
    "ZnO_wurtzite",
    "SrTiO3_perovskite",
    "P_triclinic_model",
]


def cell_from_params(a, b, c, alpha, beta, gamma):
    """Return a 3 x 3 cell from conventional lattice parameters."""

    al, be, ga = np.radians([alpha, beta, gamma])
    va = np.array([a, 0.0, 0.0])
    vb = np.array([b * np.cos(ga), b * np.sin(ga), 0.0])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz = np.sqrt(max(0.0, c * c - cx * cx - cy * cy))
    return np.array([va, vb, [cx, cy, cz]])


def build_host(name):
    """Build the parent crystal for a structure name."""

    if name == "Al_fcc":
        return bulk("Al", "fcc", a=4.05, cubic=True)
    if name == "Cu_fcc":
        return bulk("Cu", "fcc", a=3.615, cubic=True)
    if name == "Fe_bcc":
        return bulk("Fe", "bcc", a=2.866, cubic=True)
    if name == "W_bcc":
        return bulk("W", "bcc", a=3.165, cubic=True)
    if name == "Si_diamond":
        return bulk("Si", "diamond", a=5.431, cubic=True)
    if name == "Ge_diamond":
        return bulk("Ge", "diamond", a=5.658, cubic=True)
    if name == "GaAs_zincblende":
        return bulk("GaAs", "zincblende", a=5.653, cubic=True)
    if name == "ZnS_zincblende":
        return bulk("ZnS", "zincblende", a=5.409, cubic=True)
    if name == "NaCl_rocksalt":
        return bulk("NaCl", "rocksalt", a=5.640, cubic=True)
    if name == "MgO_rocksalt":
        return bulk("MgO", "rocksalt", a=4.212, cubic=True)
    if name == "CaF2_fluorite":
        return bulk("CaF2", "fluorite", a=5.463, cubic=True)
    if name == "CeO2_fluorite":
        return bulk("CeO2", "fluorite", a=5.411, cubic=True)
    if name == "CsCl_cesiumchloride":
        return bulk("CsCl", "cesiumchloride", a=4.123, cubic=True)
    if name == "SrTiO3_perovskite":
        a = 3.905
        cell = np.diag([a, a, a])
        scaled = [
            (0.0, 0.0, 0.0),
            (0.5, 0.5, 0.5),
            (0.5, 0.5, 0.0),
            (0.5, 0.0, 0.5),
            (0.0, 0.5, 0.5),
        ]
        return Atoms("SrTiOOO", scaled_positions=scaled, cell=cell, pbc=True)
    if name == "Mg_hcp":
        return bulk("Mg", "hcp", a=3.209, c=5.211)
    if name == "Ti_hcp":
        return bulk("Ti", "hcp", a=2.951, c=4.680)
    if name == "Zn_hcp":
        return bulk("Zn", "hcp", a=2.665, c=4.947)
    if name == "ZnO_wurtzite":
        return bulk("ZnO", "wurtzite", a=3.250, c=5.207)
    if name == "GaN_wurtzite":
        return bulk("GaN", "wurtzite", a=3.189, c=5.185)
    if name == "Sn_bct":
        return bulk("Sn", "bct", a=5.831, c=3.182)
    if name == "TiO2_rutile":
        a, c, u = 4.5937, 2.9587, 0.3048
        cell = np.diag([a, a, c])
        scaled = [
            (0.0, 0.0, 0.0),
            (0.5, 0.5, 0.5),
            (u, u, 0.0),
            (-u, -u, 0.0),
            (0.5 + u, 0.5 - u, 0.5),
            (0.5 - u, 0.5 + u, 0.5),
        ]
        return Atoms("TiTiOOOO", scaled_positions=scaled, cell=cell, pbc=True)
    if name == "Bi_rhomb":
        return bulk("Bi", "rhombohedral", a=4.740, alpha=57.3)
    if name == "P_orth_model":
        return Atoms(
            "P",
            positions=[[0.0, 0.0, 0.0]],
            cell=np.diag([3.3136, 10.473, 4.3748]),
            pbc=True,
        )
    if name == "P_monoclinic_model":
        return Atoms(
            "P",
            positions=[[0.0, 0.0, 0.0]],
            cell=cell_from_params(5.0, 6.0, 7.0, 90.0, 100.0, 90.0),
            pbc=True,
        )
    if name == "P_triclinic_model":
        return Atoms(
            "P",
            positions=[[0.0, 0.0, 0.0]],
            cell=cell_from_params(5.0, 6.0, 7.0, 78.0, 83.0, 71.0),
            pbc=True,
        )
    raise KeyError(name)


_HOST_CACHE = {}


def _host(name):
    if name not in _HOST_CACHE:
        _HOST_CACHE[name] = build_host(name)
    return _HOST_CACHE[name]


def in_plane_geometry(raw):
    cell = np.asarray(raw.cell, dtype=float)
    a, b = cell[0], cell[1]
    la = float(np.linalg.norm(a))
    lb = float(np.linalg.norm(b))
    cosg = float(np.dot(a, b) / (la * lb)) if la and lb else 0.0
    gamma = float(np.degrees(np.arccos(np.clip(cosg, -1.0, 1.0))))
    if abs(cosg) < 1e-6:
        kind = "rectangular"
    elif abs(la - lb) <= 1e-4 * max(la, lb) and abs(cosg - 0.5) < 1e-4:
        kind = "hexagonal"
    else:
        kind = "oblique"
    return {
        "a_length": la,
        "b_length": lb,
        "gamma_deg": gamma,
        "in_plane_kind": kind,
        "aspect_ratio": max(la, lb) / min(la, lb) if la and lb else None,
    }


def rotate_slab(raw, angle_deg):
    """Rotate about z and restore the right-handed slab gauge."""

    atoms = raw.copy()
    atoms.rotate(angle_deg, "z", rotate_cell=True, center=(0.0, 0.0, 0.0))
    cell = np.asarray(atoms.cell, dtype=float).copy()
    flipped_b = False
    if cell[1, 1] < 0.0:
        cell[1] *= -1.0
        flipped_b = True
    if cell[2, 2] < 0.0:
        cell[2] *= -1.0
    atoms.set_cell(cell, scale_atoms=False)
    atoms.wrap()
    return atoms, flipped_b


def _check_certificate(raw, result):
    cell_out = np.asarray(result.atoms.cell, dtype=float)
    vol_in = float(abs(np.linalg.det(raw.cell)))
    vol_out = float(abs(np.linalg.det(cell_out)))
    rho_in = len(raw) / vol_in
    rho_out = len(result.atoms) / vol_out
    p, q, r, s = result.matrix
    det_m = p * s - q * r
    off = float(np.max(np.abs(cell_out - np.diag(np.diag(cell_out)))))
    scale = max(1.0, float(np.max(np.abs(cell_out))))
    checks = {
        "index_equals_det": bool(det_m == result.index),
        "atom_count": bool(len(result.atoms) == result.index * len(raw)),
        "volume_ratio": bool(abs(vol_out / vol_in - result.index) < 1e-6 * max(1, result.index)),
        "density_ratio": bool(abs(rho_out / rho_in - 1.0) < 1e-6),
        "orthogonal": bool(off <= 1e-8 * scale),
    }
    return {
        "ok": all(checks.values()),
        "checks": checks,
        "off_diagonal": off,
        "volume_ratio": vol_out / vol_in,
        "density_ratio": rho_out / rho_in,
        "index": result.index,
        "matrix": list(result.matrix),
    }


def run_raeo(raw, bounds):
    attempts = []
    for bound in bounds:
        t0 = time.perf_counter()
        try:
            result = orthogonalize_raeo(raw.copy(), max_repetitions=bound)
        except Exception as exc:  # noqa: BLE001
            attempts.append(
                {
                    "bound": bound,
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                    "seconds": time.perf_counter() - t0,
                }
            )
            break
        dt = time.perf_counter() - t0
        if result is None:
            attempts.append({"bound": bound, "status": "no_pair", "seconds": dt})
            continue
        cert = _check_certificate(raw, result)
        attempts.append(
            {
                "bound": bound,
                "status": "exact",
                "seconds": dt,
                "index": result.index,
                "n_atoms": len(result.atoms),
                "matrix": list(result.matrix),
                "a_length": result.a_length,
                "b_length": result.b_length,
                "orthogonality_error": result.orthogonality_error,
                "noise_cleaned": bool(result.noise_cleaned),
                "certificate": cert,
            }
        )
        break
    return attempts


def run_task(task):
    """Run one slab/orientation job.  This function is importable by workers."""

    suite = task["suite"]
    name = task["structure"]
    hkl = tuple(task["hkl"])
    max_index = task["max_index"]
    angle = task.get("angle_deg")
    t0 = time.perf_counter()
    try:
        raw = surface(_host(name), hkl, layers=3, periodic=True)
    except Exception as exc:  # noqa: BLE001
        return {
            **task,
            "status": "surface_error",
            "error": f"{type(exc).__name__}: {exc}",
            "seconds": time.perf_counter() - t0,
        }
    flipped_b = None
    if angle is not None:
        raw, flipped_b = rotate_slab(raw, angle)
    geometry = in_plane_geometry(raw)
    record = {
        **task,
        "formula": raw.get_chemical_formula(),
        "raw_n_atoms": len(raw),
        "raw_cell": np.round(np.asarray(raw.cell, dtype=float), 8).tolist(),
        "raw_gauge_error": float(slab_gauge_error(raw)),
        "raw_b_y": float(np.asarray(raw.cell)[1, 1]),
        "raw_c_z": float(np.asarray(raw.cell)[2, 2]),
        "alpha_gs": float(gs_coefficient(raw)),
        "gs_valid": bool(gs_is_lattice_basis(raw)),
        "flipped_b": flipped_b,
        "geometry": geometry,
        "surface_seconds": time.perf_counter() - t0,
    }
    if angle is None:
        attempts = run_raeo(raw, [5, 14, 20] if suite in {"breadth", "highindex"} else [14])
    else:
        attempts = run_raeo(raw, [14])
    record["attempts"] = attempts

    successful = [a for a in attempts if a["status"] == "exact"]
    if successful:
        record["status"] = "exact"
        record["effective_bound"] = successful[0]["bound"]
        record["effective"] = successful[0]
        record["certificate_ok"] = bool(successful[0]["certificate"]["ok"])
        record["raeo_seconds"] = sum(a["seconds"] for a in attempts)
    else:
        error = [a for a in attempts if a["status"] == "error"]
        if error:
            record["status"] = "error"
            record["error"] = error[0]["error"]
        else:
            record["status"] = f"refused_n{attempts[-1]['bound']}"
        record["certificate_ok"] = None
        record["raeo_seconds"] = sum(a["seconds"] for a in attempts)
    record["total_seconds"] = time.perf_counter() - t0
    return record


def build_tasks(suites):
    tasks = []
    if "breadth" in suites:
        for name in STRUCTURES:
            for hkl in canonical_indices(2):
                tasks.append(
                    {
                        "suite": "breadth",
                        "structure": name,
                        "hkl": list(hkl),
                        "max_index": 2,
                        "angle_deg": None,
                    }
                )
    if "highindex" in suites:
        for name in HIGH_INDEX_STRUCTURES:
            for hkl in canonical_indices(3):
                tasks.append(
                    {
                        "suite": "highindex",
                        "structure": name,
                        "hkl": list(hkl),
                        "max_index": 3,
                        "angle_deg": None,
                    }
                )
    if "rotation" in suites:
        for name in ROTATION_STRUCTURES:
            for hkl in canonical_indices(1):
                for angle in (17.0, 43.0):
                    tasks.append(
                        {
                            "suite": "rotation",
                            "structure": name,
                            "hkl": list(hkl),
                            "max_index": 1,
                            "angle_deg": angle,
                        }
                    )
    return tasks


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", default="revision/data/raeo_robustness.json")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--suites", default="breadth,highindex,rotation")
    parser.add_argument("--only", default="", help="comma-separated structure names")
    parser.add_argument("--max-tasks", type=int, default=0)
    args = parser.parse_args()

    suites = [s.strip() for s in args.suites.split(",") if s.strip()]
    only = {s.strip() for s in args.only.split(",") if s.strip()}
    tasks = build_tasks(suites)
    if only:
        tasks = [t for t in tasks if t["structure"] in only]
    if args.max_tasks:
        tasks = tasks[: args.max_tasks]
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    jsonl = out.with_suffix(".jsonl")

    metadata = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "ase": __import__("ase").__version__,
        "raeo_sha256": hashlib.sha256(Path("revision/raeo.py").read_bytes()).hexdigest(),
        "suites": suites,
        "structures": {
            name: {"system": v[0], "type": v[1], "family": v[2]}
            for name, v in STRUCTURES.items()
        },
        "high_index_structures": HIGH_INDEX_STRUCTURES,
        "rotation_structures": ROTATION_STRUCTURES,
        "rotation_angles_deg": [17.0, 43.0],
        "slab_layers": 3,
        "bounds": [5, 14, 20],
        "canonical_orientations": {"max_index_2": len(canonical_indices(2)), "max_index_3": len(canonical_indices(3))},
        "tasks": len(tasks),
    }
    print("tasks", len(tasks), "workers", args.workers, flush=True)

    records = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_task, t): t for t in tasks}
        with jsonl.open("w", encoding="utf-8") as handle:
            for i, fut in enumerate(as_completed(futures), 1):
                try:
                    rec = fut.result()
                except Exception as exc:  # noqa: BLE001
                    task = futures[fut]
                    rec = {
                        **task,
                        "status": "worker_error",
                        "error": f"{type(exc).__name__}: {exc}",
                    }
                records.append(rec)
                handle.write(json.dumps(rec, ensure_ascii=False) + "\n")
                handle.flush()
                if i % 100 == 0 or i == len(tasks):
                    print(f"{i}/{len(tasks)} elapsed {time.time()-t0:.1f}s", flush=True)
    metadata["elapsed_s"] = time.time() - t0
    metadata["records"] = len(records)
    out.write_text(json.dumps({"metadata": metadata, "records": records}, indent=2), encoding="utf-8")
    print("saved", out, "records", len(records), "elapsed", round(metadata["elapsed_s"], 1))


if __name__ == "__main__":
    main()
