"""Generate the raw SAED data used in the revised manuscript.

Run with the isolated abTEM 1.1.0 installation. The 1.1.0 defaults (exact
free-space propagator; commensurate potential grids and slicing) are retained;
no legacy 1.0.x propagator settings are forced.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from ase.build import bulk, surface


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", required=True)
    parser.add_argument("--out", default="revision/data")
    args = parser.parse_args()

    sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

    import abtem
    from revision.raeo import orthogonalize_raeo
    from revision.saed import bin_to_grid, compare_images, radial_profile, simulate_raw

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    al = bulk("Al", "fcc", a=4.05, cubic=True)

    raeo = {}
    for hkl in [(1, 1, 2), (1, 2, 1), (2, 1, 1)]:
        slab = surface(al, hkl, layers=3, periodic=True)
        result = orthogonalize_raeo(slab, max_repetitions=5)
        if result is None:
            raise RuntimeError(f"RAEO failed for Al {hkl}")
        raeo[hkl] = result
        raw, sampling = simulate_raw(result.atoms * (4, 4, 10))
        key = "Al_" + "".join(str(v) for v in hkl) + "_raeo"
        np.savez_compressed(out / f"saed_{key}.npz", pattern=raw, sampling=np.array(sampling))
        print(key, raw.shape, sampling, raw.max(), flush=True)

    raw211 = surface(al, (2, 1, 1), layers=3, periodic=True)
    ab211 = abtem.orthogonalize_cell(raw211, max_repetitions=5)
    if isinstance(ab211, tuple):
        ab211 = ab211[0]
    ab_pattern, ab_sampling = simulate_raw(ab211 * (4, 4, 10))
    np.savez_compressed(
        out / "saed_Al_211_abtem60.npz",
        pattern=ab_pattern,
        sampling=np.array(ab_sampling),
    )
    raeo60 = orthogonalize_raeo(raw211, max_repetitions=5).atoms * (5, 1, 1)
    raeo60_pattern, raeo60_sampling = simulate_raw(raeo60 * (4, 4, 10))
    np.savez_compressed(
        out / "saed_Al_211_raeo60.npz",
        pattern=raeo60_pattern,
        sampling=np.array(raeo60_sampling),
    )
    print("Al_211_abtem60", ab_pattern.shape, ab_sampling, flush=True)
    print("Al_211_raeo60", raeo60_pattern.shape, raeo60_sampling, flush=True)

    metrics = {}
    for key, hkl in [
        ("112", (1, 1, 2)),
        ("121", (1, 2, 1)),
        ("211", (2, 1, 1)),
    ]:
        metrics[f"Al_{key}_raeo"] = np.load(out / f"saed_Al_{key}_raeo.npz")["pattern"]

    pair_metrics = {}
    pair_metrics_masked = {}
    for a, b in [("112", "121"), ("112", "211"), ("121", "211")]:
        pair_metrics[f"{a}_vs_{b}"] = compare_images(metrics[f"Al_{a}_raeo"], metrics[f"Al_{b}_raeo"])
        pair_metrics_masked[f"{a}_vs_{b}"] = compare_images(
            metrics[f"Al_{a}_raeo"], metrics[f"Al_{b}_raeo"], r_inner=5.0
        )
        print("pair", a, b, pair_metrics[f"{a}_vs_{b}"], flush=True)

    # Same-atom-count (60) comparison: abTEM's exact 60-atom cell and a 5x
    # RAEO supercell with the same area and atom count.
    n = 256
    a_bin = bin_to_grid(ab_pattern, ab_sampling, n=n)
    r_bin = bin_to_grid(raeo60_pattern, raeo60_sampling, n=n)
    same_n = compare_images(a_bin, r_bin)
    print("same-N 60 comparison", same_n, flush=True)
    r_a, prof_a = radial_profile(a_bin, n_bins=120, r_max=120)
    r_r, prof_r = radial_profile(r_bin, n_bins=120, r_max=120)
    prof_corr = float(np.corrcoef(prof_a, prof_r)[0, 1])
    same_n["radial_profile_pearson"] = prof_corr
    print("radius profile corr", prof_corr, flush=True)

    summary = {
        "abtem_version": abtem.__version__,
        "al_112_121_211_raeo": pair_metrics,
        "al_112_121_211_raeo_central_masked_r5": pair_metrics_masked,
        "al_211_60_atoms": same_n,
        "grid": {"n": n, "extent_mrad": 70.0},
    }
    (out / "saed_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("saved", out / "saed_metrics.json")


if __name__ == "__main__":
    main()
