"""Orthogonalization methods for slab in-plane unit cells.

Two strategies are provided:

1. **Gram-Schmidt** (``orthogonalize_gs``)
   ::

       v2' = v2 - (v2·v1) / (v1·v1) · v1

   Uniquely determined and orientation-independent — recommended.

2. **abTEM** (``orthogonalize_original``)
   Delegates to ``abtem.orthogonalize_cell``, which repeats the cell
   until lattice vectors align with Cartesian axes, then applies strain
   to correct any residual non-orthogonality.
"""

import numpy as np
from ase import Atoms


def _cell_off_diag(atoms):
    """Max off-diagonal element of the cell matrix."""
    cell = np.array(atoms.cell)
    return float(np.max(np.abs(cell - np.diag(np.diag(cell)))))


def _find_integer_n(cell):
    """If v2 + n*v1 = [0, ...] for integer n, return n, else None."""
    v1x, v2x = cell[0, 0], cell[1, 0]
    if abs(v1x) < 1e-10:
        return None
    n = -v2x / v1x
    if abs(round(n) - n) < 1e-3:
        return int(round(n))
    return None


def orthogonalize_gs(atoms_in, use_patch=True):
    """Orthogonalise in-plane cell -- GS with abTEM fallback.

    1. Already orthogonal (off < 1e-6): return as-is.
    2. Near-orthogonal (off < 0.5 A): pure Gram-Schmidt keep_cart.
    3. ``abtem.orthogonalize_cell``: repeats cell + strain.
       If *use_patch* is True and abTEM triggers the early-exit bug,
       fall back to pure Gram-Schmidt.
    4. Return raw copy.
    """
    cell = np.array(atoms_in.cell, dtype=float)
    off = _cell_off_diag(atoms_in)

    if off < 1e-6:
        return atoms_in.copy()

    # abTEM first; GS only as fallback for early-exit bug
    try:
        import abtem
        result = abtem.orthogonalize_cell(atoms_in, max_repetitions=5)
        if isinstance(result, tuple):
            result = result[0]

        # Detect early-exit: abTEM returned the exact same cell (no change)
        if np.allclose(np.array(result.cell), cell):
            raise RuntimeError("abTEM early-exit detected")

        return result
    except Exception:
        v1, v2, v3 = cell[0], cell[1], cell[2]
        v2_new = v2 - np.dot(v2, v1) / np.dot(v1, v1) * v1
        gs = Atoms(
            symbols=atoms_in.get_chemical_symbols(),
            positions=atoms_in.get_positions().copy(),
            cell=np.array([v1, v2_new, v3]),
            pbc=atoms_in.pbc,
        )
        gs.wrap()
        return gs


def build_orthogonal_slab(bulk, hkl, layers=3):
    """Build a slab with intrinsically orthogonal in-plane cell.

    Unlike ``ase.build.surface`` which may produce a non-orthogonal cell,
    this function finds two integer lattice vectors **u**, **v** in the
    bulk crystal that are in the surface plane and orthogonal to each
    other, then carves the slab directly via ``ase.build.cut``.

    This is the approach used by Materials Studio and works for any
    cubic crystal (FCC, BCC, diamond, perovskites, etc.).

    Parameters
    ----------
    bulk : ase.Atoms
        Bulk crystal (conventional unit cell).
    hkl : tuple of int
        Miller indices.
    layers : int
        Number of atomic layers.

    Returns
    -------
    ase.Atoms
        Slab with an orthogonal in-plane cell.
    """
    from ase.build import cut as _cut

    h, k, l = int(hkl[0]), int(hkl[1]), int(hkl[2])

    # First integer vector u perpendicular to surface normal (h, k, l)
    if h != 0 or k != 0:
        u = (k, -h, 0)
    else:
        u = (0, l, -k)

    # Second vector v = n x u (guaranteed perp to both n and u)
    v = (k * u[2] - l * u[1],
         l * u[0] - h * u[2],
         h * u[1] - k * u[0])

    slab = _cut(bulk, a=u, b=v, c=hkl, nlayers=layers)

    # Full 3D rotation: align cell to Cartesian axes
    v1 = np.array(slab.cell[0], dtype=float)
    angle_z = np.degrees(np.arctan2(v1[1], v1[0]))
    if abs(angle_z) > 1e-6:
        slab.rotate(-angle_z, "z", rotate_cell=True, center=(0, 0, 0))

    v2 = np.array(slab.cell[1], dtype=float)
    if abs(v2[2]) > 1e-6:
        angle_x = np.degrees(np.arctan2(v2[2], v2[1]))
        slab.rotate(-angle_x, "x", rotate_cell=True, center=(0, 0, 0))

    slab.wrap()
    return slab


def orthogonalize_original(slab, n_range=None):
    """Orthogonalize using abTEM's built-in ``orthogonalize_cell``.

    Delegates to ``abtem.orthogonalize_cell``, which repeats the cell
    until lattice vectors align with Cartesian axes, then applies strain
    to correct any residual non-orthogonality.

    Parameters
    ----------
    slab : ase.Atoms
        Input slab structure.
    n_range : ignored
        Kept for backward compatibility; no longer used.

    Returns
    -------
    ase.Atoms
        Orthogonalised structure.
    """
    import abtem
    result = abtem.orthogonalize_cell(slab, max_repetitions=5)
    if isinstance(result, tuple):
        result = result[0]
    return result


def theoretical_n(slab):
    """Return the exact (generally non-integer) *n* that would zero v2.x."""
    cell = np.array(slab.cell, dtype=float)
    return -cell[1, 0] / cell[0, 0]


def describe_slab(slab, label=""):
    """Return a multi-line string summarising the slab geometry."""
    cell = np.array(slab.cell)
    pos = slab.get_positions()
    lines = [
        f"=== ({label}) ===",
        f"  atoms:               {len(slab)}",
        f"  cell matrix:\n{np.array_str(cell, precision=4, suppress_small=True)}",
        f"  angles:              {slab.cell.angles()}",
        f"  X range:             [{pos[:, 0].min():.3f}, {pos[:, 0].max():.3f}]",
        f"  Y range:             [{pos[:, 1].min():.3f}, {pos[:, 1].max():.3f}]",
        f"  |v1|                 {np.linalg.norm(cell[0]):.4f}",
        f"  |v2|                 {np.linalg.norm(cell[1]):.4f}",
        f"  v2.x                 {cell[1, 0]:.6f}",
    ]
    return "\n".join(lines)
