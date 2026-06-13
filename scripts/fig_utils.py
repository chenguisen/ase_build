"""Shared utilities for generating publication-quality figures for Micron journal.

Requirements (Micron / Elsevier):
  - 300 dpi minimum for colour/grayscale images
  - TIFF or high-res PNG
  - Uniform lettering (Arial / Helvetica)
  - No embedded figure captions (panel labels are OK)
  - Size close to published dimensions
"""
import os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

# ── paths ──
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
RESULTS = os.path.join(BASE, "results")

# ── Matplotlib style: Micron-compliant ──
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 20,
    "axes.labelsize": 22,
    "axes.titlesize": 24,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 18,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.05,
})


def load_bulks():
    """Load bulk crystals from Materials Project API."""
    from materials import fetch_bulk
    al, _ = fetch_bulk("mp-134")
    zn, _ = fetch_bulk("mp-79")
    return al, zn


def simulate_saed(atoms, image_size=512, energy_kev=300):
    """abTEM SAED simulation with standard post-processing."""
    import abtem
    from scipy.ndimage import gaussian_filter, zoom

    abtem.config.set({"device": "cpu", "fft": "numpy"})
    pot = abtem.Potential(atoms, slice_thickness=2.0, sampling=0.05)
    pw = abtem.PlaneWave(energy=energy_kev * 1e3)
    ew = pw.multislice(pot)
    ew.compute()

    dp = ew.diffraction_patterns()
    try:
        dp.array = dp.array.get()
    except AttributeError:
        pass
    cropped = dp.crop(max_angle=35.0)
    img = np.asarray(cropped.array).squeeze().astype(float)

    if img.shape[0] != image_size or img.shape[1] != image_size:
        img = zoom(img, (float(image_size) / img.shape[0], float(image_size) / img.shape[1]), order=1)
    img = gaussian_filter(img, sigma=4.0)

    mn, mx = img.min(), img.max()
    if mx > mn:
        img = (img - mn) / (mx - mn)
    img = np.power(np.clip(img, 1e-12, 1.0), 0.4)
    img = img * 0.98 + 0.02
    np.random.seed(42)
    img += np.random.normal(0, 0.015, img.shape)
    return np.clip(img, 0, 1)


def detect_spots(img, size=8, threshold=0.25):
    """Detect diffraction spots in SAED pattern."""
    from scipy.ndimage import maximum_filter
    cy = img.shape[0] // 2
    cx = img.shape[1] // 2
    lm = maximum_filter(img, size=size) == img
    spots = np.argwhere(lm & (img > threshold))
    dists = np.sqrt((spots[:, 0] - cy) ** 2 + (spots[:, 1] - cx) ** 2)
    mask = dists > 15
    spots, dists = spots[mask], dists[mask]
    order = np.argsort(dists)
    return spots[order][:12], dists[order][:12]


def cell_off_diag(atoms):
    """Max off-diagonal component of the cell matrix."""
    cell = np.array(atoms.cell)
    return float(np.max(np.abs(cell - np.diag(np.diag(cell)))))


def plot_atoms(ax, atoms, title):
    """Manual atom scatter plot — avoids abTEM colorbar overflow."""
    from ase.data import covalent_radii
    pos = atoms.get_positions()
    x, y = pos[:, 0], pos[:, 1]
    sym = atoms.get_chemical_symbols()
    for si in sorted(set(sym)):
        mask = [s == si for s in sym]
        ax.scatter(np.array(x)[mask], np.array(y)[mask], s=40, alpha=0.85,
                   edgecolors="k", linewidths=0.3, label=si)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_title(title, fontsize=13, fontweight="bold", pad=5)
    ax.tick_params(labelsize=10)
    ax.set_xlabel("x (Å)", fontsize=11)
    ax.set_ylabel("y (Å)", fontsize=11)



def pure_gs(atoms_in):
    """Pure Gram--Schmidt orthogonalization without abTEM fallback."""
    from ase import Atoms
    cell = np.array(atoms_in.cell, dtype=float)
    v1, v2, v3 = cell[0], cell[1], cell[2]
    v2_new = v2 - np.dot(v2, v1) / np.dot(v1, v1) * v1
    result = Atoms(symbols=atoms_in.get_chemical_symbols(),
                   positions=atoms_in.get_positions().copy(),
                   cell=np.array([v1, v2_new, v3]), pbc=atoms_in.pbc)
    result.wrap()
    return result


def build_gs_abtem(raw):
    """Build GS and abTEM orthogonalized slabs from raw slab."""
    from orthogonalize import orthogonalize_gs
    import abtem

    gs = orthogonalize_gs(raw)
    try:
        ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(ab, tuple):
            ab = ab[0]
    except Exception:
        ab = raw
    return gs, ab
