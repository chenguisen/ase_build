"""Raw SAED helpers for the revision.

No blur, power transform, background, noise, min-max rescaling, or clipping is
applied.  Intensities are kept in abTEM's native arbitrary units; when two
cells of different sizes are compared, they are mapped to a common angular
grid by area-weighted binning, not by per-pattern visual rescaling.
"""

from __future__ import annotations

import numpy as np


def simulate_raw(
    atoms,
    energy_eV: float = 300_000.0,
    sampling: float = 0.05,
    slice_thickness: float = 2.0,
    max_angle_mrad: float = 35.0,
):
    """Run a plane-wave multislice calculation and return the raw SAED array."""

    import abtem

    abtem.config.set({"device": "cpu", "fft": "numpy"})
    potential = abtem.Potential(atoms, slice_thickness=slice_thickness, sampling=sampling)
    waves = abtem.PlaneWave(energy=energy_eV).multislice(potential)
    waves.compute()
    dp = waves.diffraction_patterns(renormalize=False).copy()
    array = getattr(dp.array, "get", lambda: dp.array)()
    cropped = dp.crop(max_angle=max_angle_mrad)
    raw = np.asarray(cropped.array).squeeze().astype(float)
    return raw, tuple(float(x) for x in cropped.angular_sampling)


def bin_to_grid(array, sampling, n: int = 256, extent_mrad: float = 70.0):
    """Area-weighted binning onto an n x n angular grid covering +/- extent/2."""

    sy, sx = sampling
    ny, nx = array.shape
    y = (np.arange(ny) - (ny - 1) / 2.0) * sy
    x = (np.arange(nx) - (nx - 1) / 2.0) * sx
    yy, xx = np.meshgrid(y, x, indexing="ij")
    width = extent_mrad / n
    ix = np.floor((xx + extent_mrad / 2.0) / width).astype(int)
    iy = np.floor((yy + extent_mrad / 2.0) / width).astype(int)
    keep = (ix >= 0) & (ix < n) & (iy >= 0) & (iy < n)
    out = np.zeros((n, n), dtype=float)
    np.add.at(out, (iy[keep], ix[keep]), array[keep] * (sx * sy))
    return out / (width * width)


def radial_profile(image, n_bins: int = 180, r_max: float | None = None):
    """Azimuthally averaged intensity as a function of pixel radius."""

    ny, nx = image.shape
    cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.sqrt((yy - cy) ** 2 + (xx - cx) ** 2)
    if r_max is None:
        r_max = min(ny, nx) / 2.0 - 1.0
    bins = np.linspace(0.0, r_max, n_bins + 1)
    idx = np.clip(np.digitize(rr.ravel(), bins) - 1, 0, n_bins - 1)
    sums = np.bincount(idx, weights=image.ravel(), minlength=n_bins)
    counts = np.bincount(idx, minlength=n_bins)
    centers = 0.5 * (bins[:-1] + bins[1:])
    profile = np.divide(sums, counts, out=np.zeros_like(sums, dtype=float), where=counts > 0)
    return centers, profile


def compare_images(a, b, r_inner: float = 0.0):
    """Raw-intensity comparison metrics, optionally excluding the central disk."""

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError(f"shape mismatch: {a.shape} vs {b.shape}")
    if r_inner > 0:
        ny, nx = a.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        rr = np.sqrt((yy - (ny - 1) / 2.0) ** 2 + (xx - (nx - 1) / 2.0) ** 2)
        mask = rr >= r_inner
        a = a[mask]
        b = b[mask]
    return {
        "pearson": float(np.corrcoef(a.ravel(), b.ravel())[0, 1]),
        "relative_l2": float(np.linalg.norm(a - b) / np.linalg.norm(a)),
        "max_abs_difference": float(np.max(np.abs(a - b))),
        "max_relative_difference": float(np.max(np.abs(a - b)) / np.max(np.abs(a))),
    }
