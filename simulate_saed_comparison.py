#!/usr/bin/env python3
"""
Compare SAED patterns from different orthogonalization methods.

For a given crystal and zone axes, build slabs via three methods
(raw / GS / abTEM), replicate to (4,4,4), simulate SAED via abTEM,
and save a side-by-side comparison figure.

Usage
-----
.. code:: bash

    # Default: Al (112) and (211)
    python saed_agent/ase_build/simulate_saed_comparison.py

    # Custom crystal and zone axes
    python saed_agent/ase_build/simulate_saed_comparison.py \
        --material mp-79 --za 112,211 --out-dir /tmp
"""

import os
import sys
from pathlib import Path

_PROJ = Path(__file__).resolve().parents[2]
if str(_PROJ) not in sys.path:
    sys.path.insert(0, str(_PROJ))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from saed_agent.ase_build.config import RESULTS_DIR
from saed_agent.ase_build.materials import fetch_bulk
from saed_agent.ase_build.orthogonalize import orthogonalize_gs
from saed_agent.ase_build.utils import ensure_dir


def za_label(hkl):
    return "".join(str(x) for x in hkl)


def parse_za_list(s):
    """Parse comma-separated Miller indices e.g. '112,211' -> [(1,1,2), (2,1,1)]."""
    result = []
    for item in s.split(","):
        item = item.strip()
        if len(item) == 3 and item.isdigit():
            result.append(tuple(int(c) for c in item))
        else:
            raise ValueError(f"Invalid Miller indices: {item!r}")
    return result


def simulate_saed(atoms, reps=(4, 4, 4), max_angle_mrad=35,
                  energy_kev=300, device="cpu",
                  image_size=512, spot_sigma=4.0,
                  background_level=0.02, noise_level=0.015,
                  seed=42):
    """Run abTEM SAED with post-processing matching tem_simulator pipeline.

    Steps: resize -> Gaussian blur -> normalise -> power transform -> bg & noise
    """
    from scipy.ndimage import gaussian_filter, zoom
    import abtem

    rep = atoms * reps
    abtem.config.set({"device": device, "fft": "numpy"})

    potential = abtem.Potential(rep, slice_thickness=2.0, sampling=0.05)
    plane_wave = abtem.PlaneWave(energy=energy_kev * 1e3)
    exit_wave = plane_wave.multislice(potential)
    exit_wave.compute()

    dp = exit_wave.diffraction_patterns()
    dp_cpu = dp.copy()
    try:
        dp_cpu.array = dp_cpu.array.get()
    except AttributeError:
        pass
    cropped = dp_cpu.crop(max_angle=max_angle_mrad)
    img = np.asarray(cropped.array).squeeze().astype(float)

    # Resize
    if img.shape[0] != image_size or img.shape[1] != image_size:
        img = zoom(img.astype(float),
                   (image_size / img.shape[0], image_size / img.shape[1]),
                   order=1)

    # Gaussian blur
    if spot_sigma > 0:
        img = gaussian_filter(img, sigma=spot_sigma)

    # Normalise
    mn, mx = float(img.min()), float(img.max())
    if mx > mn:
        img = (img - mn) / (mx - mn)
    else:
        img = np.zeros_like(img)

    # Power transform (matches saed_config: saed_visualization_transform_power=0.4)
    img = np.power(np.clip(img, 1e-12, 1.0), 0.4)

    # Background + noise
    np.random.seed(seed)
    img = img * (1.0 - background_level) + background_level
    if noise_level > 0:
        img += np.random.normal(0.0, noise_level, img.shape)
    img = np.clip(img, 0.0, 1.0)

    return img, len(rep)


def cell_orthogonality(atoms):
    cell = np.array(atoms.cell)
    return np.max(np.abs(cell - np.diag(np.diag(cell))))


def make_figure(name, mid, za_list, out_dir, use_patch=True):
    """2 rows (atoms + SAED) x 3 cols (raw/GS/abTEM)."""
    import abtem
    from ase.build import surface as _surface

    bulk, meta = fetch_bulk(mid)
    files = []

    for hkl in za_list:
        zl = za_label(hkl)
        raw = _surface(bulk, hkl, layers=3, periodic=True)
        gs = orthogonalize_gs(raw, use_patch=use_patch)
        ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(ab, tuple):
            ab = ab[0]

        slabs = {"raw": raw, "GS": gs, "abTEM": ab}
        fig, axes = plt.subplots(3, 3, figsize=(15, 15))

        # Warm-up to avoid cold-start scheduling skew
        try:
            simulate_saed(raw)
        except Exception:
            pass

        simg = {}
        for method, atoms in slabs.items():
            try:
                simg[method] = simulate_saed(atoms)[0]
            except Exception:
                simg[method] = None

        for mi, method in enumerate(["raw", "GS", "abTEM"]):
            atoms = slabs[method]
            off = cell_orthogonality(atoms)
            rep = atoms * (4, 4, 4)

            # Row 0: supercell atoms
            ax_atom = axes[0, mi]
            try:
                abtem.show_atoms(rep, ax=ax_atom, plane="xy", scale=0.5)
            except Exception:
                ax_atom.text(0.5, 0.5, "viz FAIL", ha="center", va="center",
                             transform=ax_atom.transAxes, fontsize=8, color="red")
            ax_atom.set_title(f"{zl} {method}  {len(rep)} at.  base={len(atoms)} off={off:.2f}",
                              fontsize=9)

            # Row 1: SAED
            ax_saed = axes[1, mi]
            img = simg.get(method)
            if img is not None:
                ax_saed.imshow(np.clip(img, 0, 0.4), cmap="gray",
                               vmin=0, vmax=0.4, origin="lower")
            else:
                ax_saed.text(0.5, 0.5, "FAIL", ha="center", va="center",
                             transform=ax_saed.transAxes, fontsize=8, color="red")
            ax_saed.axis("off")

        # Row 2: difference maps
        diffs = [("raw vs GS", "raw", "GS"),
                 ("GS vs abTEM", "GS", "abTEM"),
                 ("raw vs abTEM", "raw", "abTEM")]
        for di, (label, a, b) in enumerate(diffs):
            ax_diff = axes[2, di]
            im_a, im_b = simg.get(a), simg.get(b)
            if im_a is None or im_b is None:
                ax_diff.text(0.5, 0.5, "N/A", ha="center", va="center",
                             transform=ax_diff.transAxes, fontsize=10)
            else:
                d = np.abs(np.clip(im_a, 0, 0.4) - np.clip(im_b, 0, 0.4))
                mx = d.max() if d.max() > 0 else 0.01
                ax_diff.imshow(d, cmap="hot", vmin=0, vmax=mx)
                ax_diff.set_title(f"{label}  |diff|  MSE={np.mean(d**2):.6e}", fontsize=9)
            ax_diff.axis("off")

        out_file = os.path.join(out_dir, f"saed_{name.lower()}_{zl}.png")
        plt.tight_layout()
        plt.savefig(out_file, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved: {out_file}")
        files.append(out_file)

    return files


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="SAED comparison across orthogonalization methods")
    parser.add_argument("--material", default="mp-134",
                        help="Materials Project ID (default: mp-134 = Al)")
    parser.add_argument("--name", default=None,
                        help="Crystal label for filenames (default: from MP)")
    parser.add_argument("--za", type=str, default="112,211",
                        help="Zone axes, comma-separated (default: 112,211)")
    parser.add_argument("--out-dir", default=None,
                        help="Output directory (default: results/)")
    parser.add_argument("--no-abtem-patch", action="store_true",
                        help="Disable abTEM early-exit bug patch")
    args = parser.parse_args()

    out_dir = ensure_dir(args.out_dir or os.path.join(RESULTS_DIR))
    za_list = parse_za_list(args.za)
    name = args.name or args.material

    print(f"Material: {args.material}  zone axes: {za_list}  output: {out_dir}")
    print(f"abTEM patch: {'ON' if not args.no_abtem_patch else 'OFF'}")
    files = make_figure(name, args.material, za_list, out_dir,
                        use_patch=not args.no_abtem_patch)
    print(f"\nDone: {len(files)} figures\n" + "\n".join(files))


if __name__ == "__main__":
    main()
