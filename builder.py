"""Build slab structures from bulk crystals.

High-level helpers that wrap ``ase.build.surface`` together with the
orthogonalization methods defined in :mod:`.orthogonalize`.

Also serves as a standalone CLI to fetch from Materials Project, build
a slab, and save as CIF / XYZ::

    python -m saed_agent.ase_build.builder       # Al (110) 默认
    python -m saed_agent.ase_build.builder --material mp-79 --hkl 1 1 0 --method GS
"""

import sys
from pathlib import Path

_PROJ = Path(__file__).resolve().parents[2]
if str(_PROJ) not in sys.path:
    sys.path.insert(0, str(_PROJ))

from ase.build import surface

from saed_agent.ase_build.orthogonalize import orthogonalize_gs, orthogonalize_original


def build_base_surface(bulk, hkl, method="GS"):
    """Build a base slab with the requested orthogonalization.

    Parameters
    ----------
    bulk : ase.Atoms
        Bulk crystal (conventional or primitive cell).
    hkl : tuple of int
        Miller indices of the zone axis / surface plane.
    method : {"original", "GS"}
        - ``"original"`` — abTEM's ``orthogonalize_cell``.
        - ``"GS"`` — Gram-Schmidt.

    Returns
    -------
    ase.Atoms
        Slab with an orthogonal in-plane cell.
    """
    slab = surface(bulk, hkl, layers=3, periodic=True)

    if method == "GS":
        return orthogonalize_gs(slab)
    if method == "original":
        return orthogonalize_original(slab)

    raise ValueError(f"Unknown method: {method!r} — choose 'original' or 'GS'")


def build_replicas(bulk, hkl, method="GS",
                   saed_reps=(4, 4, 10), cbed_reps=(8, 8, 40)):
    """Build replicated slabs for SAED and CBED simulation.

    Returns
    -------
    tuple of ase.Atoms
        ``(rep_saed, rep_cbed)``.
    """
    base = build_base_surface(bulk, hkl, method)
    return base * saed_reps, base * cbed_reps


# ── Standalone CLI ──────────────────────────────────────────────────────────


def main():
    """Fetch bulk from MP, build slab, save as CIF + XYZ."""
    import argparse
    from saed_agent.ase_build.materials import fetch_bulk

    parser = argparse.ArgumentParser(
        description="Build an orthogonalized slab from Materials Project")
    parser.add_argument("--material", default="mp-134",
                        help="Materials Project ID (default: mp-134 = Al)")
    parser.add_argument("--hkl", nargs=3, type=int, default=[1, 1, 0],
                        help="Miller indices (default: 1 1 0)")
    parser.add_argument("--method", choices=["GS", "original"], default="GS",
                        help="Orthogonalization method (default: GS)")
    parser.add_argument("--reps", nargs=3, type=int, default=[4, 4, 10],
                        help="Supercell repetitions (default: 4 4 10)")
    parser.add_argument("--out", default=None,
                        help="Output basename (default: {formula}_{hkl}_{method})")
    parser.add_argument("--no-save", action="store_true",
                        help="Print summary only, skip file output")
    args = parser.parse_args()

    mid = args.material
    hkl = tuple(args.hkl)
    hkl_str = "".join(str(x) for x in hkl)

    print(f"Fetching {mid} from Materials Project ...")
    bulk, meta = fetch_bulk(mid)
    formula = meta.get("formula", mid)
    print(f"  Formula: {formula}")
    print(f"  Cell: a={meta['lattice']['a']:.3f} b={meta['lattice']['b']:.3f} "
          f"c={meta['lattice']['c']:.3f}")

    print(f"\nBuilding slab (hkl={hkl}, method={args.method}) ...")
    base = build_base_surface(bulk, hkl, args.method)
    rep = base * tuple(args.reps)

    print(f"  Base slab: {len(base)} atoms, cell={base.cell.lengths()}")
    print(f"  Angles: {base.cell.angles()}")
    print(f"  After {args.reps} reps: {len(rep)} atoms, cell={rep.cell.lengths()}")

    if args.no_save:
        return

    out_base = args.out or f"{formula}_{hkl_str}_{args.method}"
    rep.write(f"{out_base}.cif")
    rep.write(f"{out_base}.xyz")
    print(f"  ASE formats: {out_base}.cif, {out_base}.xyz")

    # abTEM structure visualisation
    try:
        import abtem
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        abtem.show_atoms(rep, ax=axes[0], title="beam view (xy)")
        abtem.show_atoms(rep, ax=axes[1], plane="xz", title="side view (xz)")
        abtem.show_atoms(rep, ax=axes[2], plane="yz", title="side view (yz)")
        fig.tight_layout()
        fig.savefig(f"{out_base}_abtem.png", dpi=150)
        plt.close(fig)
        print(f"  abTEM preview: {out_base}_abtem.png")
    except Exception as e:
        print(f"  abTEM viz skipped: {e}")


if __name__ == "__main__":
    main()
