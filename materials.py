"""Materials Project structure retrieval — no tem_simulator dependency."""

from ase import Atoms
from ase.build import surface as ase_surface
from typing import Dict, Optional, Tuple

from .orthogonalize import orthogonalize_original, orthogonalize_gs


def _mp_structure_to_atoms(mp_structure) -> Atoms:
    """Convert a pymatgen Structure to an ASE Atoms object."""
    from pymatgen.io.ase import AseAtomsAdaptor
    adaptor = AseAtomsAdaptor()
    return adaptor.get_atoms(mp_structure)


def fetch_bulk(material_id: str, api_key: Optional[str] = None) -> Tuple[Atoms, Dict]:
    """Fetch a bulk crystal from Materials Project.

    Parameters
    ----------
    material_id : str
        Materials Project ID (e.g. ``"mp-134"``).
    api_key : str or None
        MP API key; reads ``MP_API_KEY`` env var if None.

    Returns
    -------
    atoms : ase.Atoms
        Conventional bulk cell.
    meta : dict
        ``{"material_id": ..., "formula": ..., "lattice": {...}}``.
    """
    from mp_api.client import MPRester
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    import os as _os
    from pathlib import Path as _Path

    if api_key is None:
        _dotenv = _Path(__file__).parent / ".env"
        if _dotenv.is_file():
            for _line in _dotenv.read_text().splitlines():
                _line = _line.strip()
                if _line and not _line.startswith("#"):
                    _k, _sep, _v = _line.partition("=")
                    if _sep and _k.strip() in ("MP_API_KEY", "Materials_Project_API_KEY"):
                        api_key = _v.strip()
                        break
        if api_key is None:
            api_key = _os.environ.get("MP_API_KEY")
    if not api_key:
        print(
            "No MP_API_KEY found.\n"
            "  Set it:  export MP_API_KEY='your-key-here'\n"
            "  Get a free key at: https://materialsproject.org/api"
        )
        raise RuntimeError("MP_API_KEY is required")

    with MPRester(api_key=api_key) as mpr:
        structure = mpr.get_structure_by_material_id(material_id)

    # Use conventional cell
    sga = SpacegroupAnalyzer(structure)
    conventional = sga.get_conventional_standard_structure()
    atoms = _mp_structure_to_atoms(conventional)

    lattice = conventional.lattice
    meta = {
        "material_id": material_id,
        "formula": str(conventional.composition.reduced_formula),
        "lattice": {
            "a": round(lattice.a, 4),
            "b": round(lattice.b, 4),
            "c": round(lattice.c, 4),
            "alpha": round(lattice.alpha, 2),
            "beta": round(lattice.beta, 2),
            "gamma": round(lattice.gamma, 2),
        },
    }
    return atoms, meta


def build_slab(bulk: Atoms, hkl: Tuple[int, int, int],
               method: str = "GS") -> Atoms:
    """Build a surface slab and orthogonalize.

    Parameters
    ----------
    bulk : ase.Atoms
        Bulk crystal.
    hkl : tuple of int
        Miller indices.
    method : {"original", "GS"}
        Orthogonalization method.

    Returns
    -------
    ase.Atoms
        Slab with orthogonal in-plane cell.
    """
    slab = ase_surface(bulk, hkl, layers=3, periodic=True)
    if method == "GS":
        return orthogonalize_gs(slab)
    return orthogonalize_original(slab)


def build_replicated(bulk: Atoms, hkl: Tuple[int, int, int],
                     method: str = "GS",
                     saed_reps=(4, 4, 10),
                     cbed_reps=(8, 8, 40)):
    """Build replicated slabs for SAED and CBED.

    Returns
    -------
    tuple of ase.Atoms
        ``(rep_saed, rep_cbed)``.
    """
    base = build_slab(bulk, hkl, method)
    return base * saed_reps, base * cbed_reps
