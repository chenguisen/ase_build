"""Rotation-aware exact orthogonalization (RAEO) for periodic slab cells.

The implementation is intentionally small and dependency-light.  It searches
integer combinations of the two in-plane lattice vectors for a mutually
orthogonal pair, builds the corresponding exact supercell, and rotates the
result so that the new in-plane vectors lie along +x and +y.  No strain is
applied, and every returned structure is checked against an integer-index and
atom-count invariant.  A guarded numerical cleanup (at most 1e-6 relative
off-diagonal component) handles sub-precision noise at the same scale as the
guarded branch of abTEM v1.0.11; above that threshold the cell is never
silently cleaned, projected, or strained.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from ase import Atoms


@dataclass
class RAEOResult:
    atoms: Atoms
    matrix: tuple[int, int, int, int]
    index: int
    angle_deg: float
    a_length: float
    b_length: float
    orthogonality_error: float
    alpha_gs: float
    gs_valid: bool
    noise_cleaned: bool = False


def _off_diagonal(cell: np.ndarray) -> float:
    cell = np.asarray(cell, dtype=float)
    return float(np.max(np.abs(cell - np.diag(np.diag(cell)))))


def _relative_off_diagonal(cell: np.ndarray) -> float:
    """Largest off-diagonal component relative to the largest cell length."""

    cell = np.asarray(cell, dtype=float)
    lengths = np.linalg.norm(cell, axis=1)
    denom = float(np.max(lengths)) if np.max(lengths) > 0 else 1.0
    return _off_diagonal(cell) / denom


def is_cell_orthogonal(atoms: Atoms, tol: float = 1e-8) -> bool:
    cell = np.asarray(atoms.cell, dtype=float)
    scale = max(1.0, float(np.max(np.abs(cell))))
    return _off_diagonal(cell) <= tol * scale


def slab_gauge_error(atoms: Atoms) -> float:
    """Return the violation of the in-plane slab gauge.

    The in-plane vectors must lie in xy and the third vector must lie on z.
    ASE's ``surface`` builder satisfies this gauge for the slabs used here.
    """

    cell = np.asarray(atoms.cell, dtype=float)
    a, b, c = cell
    terms = [a[2], b[2], c[0], c[1]]
    return float(np.max(np.abs(terms)))


def gs_coefficient(atoms: Atoms) -> float:
    """Projection coefficient alpha for the Gram-Schmidt step v2' = v2 - alpha v1."""

    cell = np.asarray(atoms.cell, dtype=float)
    a, b = cell[0], cell[1]
    return float(np.dot(b, a) / np.dot(a, a))


def gs_is_lattice_basis(atoms: Atoms, tol: float = 1e-7) -> bool:
    """Whether Gram-Schmidt is a unimodular (periodicity-preserving) basis change."""

    alpha = gs_coefficient(atoms)
    return abs(alpha - round(alpha)) <= tol


def find_orthogonal_pair(
    cell: np.ndarray,
    max_repetitions: int = 5,
    orth_tol: float = 1e-8,
) -> Optional[tuple[int, int, int, int, int]]:
    """Find the smallest-index exact orthogonal integer pair.

    Returns ``(index, p, q, r, s)`` with new in-plane vectors
    ``u = p*a + q*b`` and ``w = r*a + s*b``.  Among equal-index solutions,
    compact cells (small maximum edge length) are preferred.
    """

    cell = np.asarray(cell, dtype=float)
    a, b = cell[0], cell[1]
    n = int(max_repetitions)
    candidates = []
    for p in range(-n, n + 1):
        for q in range(-n, n + 1):
            if p == 0 and q == 0:
                continue
            u = p * a + q * b
            nu = float(np.linalg.norm(u))
            for r in range(-n, n + 1):
                for s in range(-n, n + 1):
                    index = p * s - q * r
                    if index <= 0:
                        continue
                    w = r * a + s * b
                    nw = float(np.linalg.norm(w))
                    if nu < 1e-10 or nw < 1e-10:
                        continue
                    if abs(float(np.dot(u, w))) > orth_tol * nu * nw:
                        continue
                    key = (
                        index,
                        round(max(nu, nw), 8),
                        round(min(nu, nw), 8),
                        round(nu, 8),
                        abs(p) + abs(q) + abs(r) + abs(s),
                        p,
                        q,
                        r,
                        s,
                    )
                    candidates.append((key, (index, p, q, r, s)))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0])
    return candidates[0][1]


def _build_exact_supercell(atoms: Atoms, p: int, q: int, r: int, s: int) -> Atoms:
    raw = atoms.copy()
    raw.wrap()
    cell = np.asarray(raw.cell, dtype=float)
    a, b, c = cell
    u = p * a + q * b
    w = r * a + s * b

    # u = p*a + q*b and w = r*a + s*b span a parallelogram whose corners
    # are 0, (p,q), (r,s), and (p+r,q+s) in raw-cell coordinates.  Cover its
    # full bounding box, including negative coordinates, so that a highly
    # skewed exact pair does not lose boundary atoms before wrapping.
    xs = (0, p, r, p + r)
    ys = (0, q, s, q + s)
    xmin, xmax = min(xs), max(xs)
    ymin, ymax = min(ys), max(ys)
    rep = raw.repeat((xmax - xmin + 1, ymax - ymin + 1, 1))
    rep.translate(xmin * a + ymin * b)
    rep.set_cell([u, w, c], scale_atoms=False)
    rep.wrap()

    # Remove periodic images that now map onto the same site.  A robust copy
    # count check below catches any loss of a boundary atom.
    scaled = np.mod(rep.get_scaled_positions(wrap=True), 1.0)
    seen = set()
    keep = []
    for i, row in enumerate(scaled):
        rounded_row = np.round(row, 8)
        rounded = np.where(np.isclose(rounded_row, 1.0), 0.0, rounded_row)
        key = (rep[i].symbol,) + tuple(rounded.tolist())
        if key in seen:
            continue
        seen.add(key)
        keep.append(i)
    out = rep[keep]
    out.wrap()
    return out


def orthogonalize_raeo(
    atoms: Atoms,
    max_repetitions: int = 5,
    orth_tol: float = 1e-8,
    numerical_tol: float = 1e-6,
) -> Optional[RAEOResult]:
    """Return a strain-free orthogonal result, or ``None``.

    ``None`` means that no exact orthogonal integer pair was found within the
    requested repetition bound.  The function never falls back to a projection
    that can change the crystal.  The integer-search branch returns an integer
    matrix and passes the atom-count/volume/density checks.  A cell handled by
    the sub-precision numerical guard is returned with ``noise_cleaned=True``
    and an identity matrix; it is not an integer-certified transformation.
    """

    gauge = slab_gauge_error(atoms)
    if gauge > 1e-7:
        raise ValueError(
            f"RAEO expects a slab with in-plane vectors in xy; gauge error={gauge:.3e} A"
        )
    gauge_cell = np.asarray(atoms.cell, dtype=float)
    if gauge_cell[1, 1] <= 0.0 or gauge_cell[2, 2] <= 0.0:
        raise ValueError(
            "RAEO requires the right-handed slab gauge with b_y > 0 and c_z > 0"
        )
    raw = atoms.copy()
    raw.wrap()
    cell = np.asarray(raw.cell, dtype=float)
    rel_off = _relative_off_diagonal(cell)
    volume_in = float(abs(np.linalg.det(cell)))

    # Numerical-noise guard, equivalent in spirit to the guarded branch of
    # abTEM v1.0.11: a cell that differs from orthogonal only at sub-precision
    # level is cleaned by removing its off-diagonal residual.  No lattice
    # search, projection, or strain is involved.  Larger deviations go to the
    # exact integer search below.
    if rel_off == 0.0:
        return RAEOResult(
            atoms=raw,
            matrix=(1, 0, 0, 1),
            index=1,
            angle_deg=0.0,
            a_length=float(raw.cell.lengths()[0]),
            b_length=float(raw.cell.lengths()[1]),
            orthogonality_error=_off_diagonal(raw.cell),
            alpha_gs=gs_coefficient(raw),
            gs_valid=gs_is_lattice_basis(raw),
            noise_cleaned=False,
        )
    if rel_off <= numerical_tol:
        cleaned = raw.copy()
        cleaned.set_cell(np.diag(np.diag(cell)))
        cleaned.wrap()
        if len(cleaned) != len(raw):
            raise RuntimeError("RAEO numerical-noise cleanup changed the atom count")
        volume_out = float(abs(np.linalg.det(cleaned.cell)))
        if abs(volume_out - volume_in) > numerical_tol * volume_in:
            raise RuntimeError(
                "RAEO numerical-noise cleanup changed the cell volume beyond tolerance"
            )
        return RAEOResult(
            atoms=cleaned,
            matrix=(1, 0, 0, 1),
            index=1,
            angle_deg=0.0,
            a_length=float(cleaned.cell.lengths()[0]),
            b_length=float(cleaned.cell.lengths()[1]),
            orthogonality_error=0.0,
            alpha_gs=gs_coefficient(raw),
            gs_valid=gs_is_lattice_basis(raw),
            noise_cleaned=True,
        )
    pair = find_orthogonal_pair(cell, max_repetitions=max_repetitions, orth_tol=orth_tol)
    if pair is None:
        return None
    index, p, q, r, s = pair
    out = _build_exact_supercell(raw, p, q, r, s)
    if len(out) != index * len(raw):
        raise RuntimeError(
            f"Atom-count invariant failed: {len(out)} != {index} * {len(raw)}"
        )
    volume_out = float(abs(np.linalg.det(out.cell)))
    if abs(volume_out - index * volume_in) > 1e-8 * max(1.0, index * volume_in):
        raise RuntimeError(
            f"Volume invariant failed: {volume_out:.6f} != {index} * {volume_in:.6f}"
        )
    if abs(len(out) / volume_out - len(raw) / volume_in) > 1e-10 * (len(raw) / volume_in):
        raise RuntimeError("Density invariant failed")

    a, b, _ = np.asarray(raw.cell, dtype=float)
    u = p * a + q * b
    w = r * a + s * b
    angle = -float(np.degrees(np.arctan2(u[1], u[0])))
    out.rotate(angle, "z", rotate_cell=True, center=(0, 0, 0))
    out.wrap()
    if not is_cell_orthogonal(out, tol=orth_tol):
        raise RuntimeError(f"RAEO output is not orthogonal: off={_off_diagonal(out.cell):.3e}")
    lengths = out.cell.lengths()
    if abs(lengths[0] - np.linalg.norm(u)) > 1e-5 or abs(lengths[1] - np.linalg.norm(w)) > 1e-5:
        raise RuntimeError("RAEO output cell lengths do not match the integer pair")
    # A rotated copy of a periodic crystal is not a lattice basis change in the
    # original Cartesian frame; the integer pair above is the certificate.
    return RAEOResult(
        atoms=out,
        matrix=(p, q, r, s),
        index=index,
        angle_deg=angle,
        a_length=float(lengths[0]),
        b_length=float(lengths[1]),
        orthogonality_error=_off_diagonal(out.cell),
        alpha_gs=gs_coefficient(raw),
        gs_valid=gs_is_lattice_basis(raw),
        noise_cleaned=False,
    )
