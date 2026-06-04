"""Regenerate results/ figures with larger fonts using MP API crystals."""
import os, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from ase.build import surface as ase_surface

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
from orthogonalize import orthogonalize_gs
from materials import fetch_bulk

OUT = os.path.join(BASE, "results")
os.makedirs(OUT, exist_ok=True)

mpl.rcParams.update({
    "font.size": 22, "axes.labelsize": 24, "axes.titlesize": 26,
    "xtick.labelsize": 20, "ytick.labelsize": 20,
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})

def simulate_saed(atoms, image_size=512):
    import abtem
    abtem.config.set({"device": "cpu", "fft": "numpy"})
    pot = abtem.Potential(atoms, slice_thickness=2.0, sampling=0.05)
    pw = abtem.PlaneWave(energy=300e3)
    ew = pw.multislice(pot)
    ew.compute()
    dp = ew.diffraction_patterns()
    try:
        dp.array = dp.array.get()
    except AttributeError:
        pass
    cropped = dp.crop(max_angle=35.0)
    img = np.asarray(cropped.array).squeeze().astype(float)
    from scipy.ndimage import zoom, gaussian_filter
    s = min(img.shape)
    if s != image_size:
        img = zoom(img, float(image_size)/s, order=1)
    img = gaussian_filter(img, sigma=4.0)
    mn, mx = img.min(), img.max()
    if mx > mn: img = (img - mn) / (mx - mn)
    img = np.power(np.clip(img, 1e-12, 1.0), 0.4)
    img = img * 0.98 + 0.02
    np.random.seed(42)
    img += np.random.normal(0, 0.015, img.shape)
    return np.clip(img, 0, 1)

def detect_spots(img, size=15, threshold=0.05):
    from scipy.ndimage import maximum_filter
    cy = img.shape[0] // 2
    lm = maximum_filter(img, size=size) == img
    spots = np.argwhere(lm & (img > threshold))
    dists = np.sqrt((spots[:,0]-cy)**2 + (spots[:,1]-cy)**2)
    m = dists > 15
    spots, dists = spots[m], dists[m]
    order = np.argsort(dists)
    return spots[order][:12], dists[order][:12]

# Load bulks from MP API
print("Loading bulk crystals...")
bulk_al, _ = fetch_bulk("mp-134")
bulk_zn, _ = fetch_bulk("mp-79")
print(f"  Al: {bulk_al.get_chemical_formula()}, {len(bulk_al)} atoms")
print(f"  Zn: {bulk_zn.get_chemical_formula()}, {len(bulk_zn)} atoms")

AL_ZONES = [((1,1,0),"110"), ((1,0,1),"101"), ((1,1,2),"112"), ((2,1,1),"211")]
ZN_ZONES = [((1,1,0),"110"), ((1,0,1),"101"), ((0,0,1),"001"), ((1,0,0),"100"),
            ((1,1,2),"112"), ((2,1,1),"211")]

# ── Al SAED 3×3 comparison ──
print("\n=== FCC Al SAED ===")
import abtem
for hkl, zl in AL_ZONES:
    raw = ase_surface(bulk_al, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(raw)
    try:
        ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(ab, tuple): ab = ab[0]
    except:
        ab = raw
    slabs = {"raw": raw, "GS": gs, "abTEM": ab}

    fig, axes = plt.subplots(3, 3, figsize=(18, 11))
    fig.subplots_adjust(wspace=0.12, hspace=0.06, left=0.06, right=0.98, top=0.95, bottom=0.04)

    simg = {}
    for method in ["raw", "GS", "abTEM"]:
        rep = slabs[method] * (4, 4, 10)
        try:
            simg[method] = simulate_saed(rep)
        except:
            simg[method] = None

    for mi, method in enumerate(["raw", "GS", "abTEM"]):
        atoms = slabs[method]
        cell = np.array(atoms.cell)
        off = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))

        ax_a = axes[0, mi]
        try:
            abtem.show_atoms(atoms * (4, 4, 10), ax=ax_a, plane="xy", scale=0.6)
        except:
            ax_a.text(0.5, 0.5, "FAIL", ha="center", va="center", transform=ax_a.transAxes, fontsize=20)
        ax_a.set_title(f"{zl} {method}  {len(atoms)} at.  off={off:.3f}", fontsize=22, fontweight="bold", pad=12)
        ax_a.tick_params(labelsize=16)

        ax_s = axes[1, mi]
        img = simg.get(method)
        if img is not None:
            ax_s.imshow(np.clip(img, 0, 0.4), cmap="gray", vmin=0, vmax=0.4, origin="lower")
        else:
            ax_s.text(0.5, 0.5, "FAIL", ha="center", va="center", transform=ax_s.transAxes, fontsize=20)
        ax_s.set_xlabel("x (px)", fontsize=20)
        ax_s.set_ylabel("y (px)", fontsize=20)
        ax_s.tick_params(labelsize=16)

    for di, (label, a, b) in enumerate([("raw vs GS", "raw", "GS"),
                                         ("GS vs abTEM", "GS", "abTEM"),
                                         ("raw vs abTEM", "raw", "abTEM")]):
        ax_d = axes[2, di]
        im_a, im_b = simg.get(a), simg.get(b)
        if im_a is None or im_b is None:
            ax_d.text(0.5, 0.5, "N/A", ha="center", va="center", transform=ax_d.transAxes, fontsize=22)
        else:
            d = np.abs(np.clip(im_a, 0, 0.4) - np.clip(im_b, 0, 0.4))
            mx = d.max() if d.max() > 0 else 0.01
            ax_d.imshow(d, cmap="hot", vmin=0, vmax=mx, origin="lower")
            mse = float(np.mean(d**2))
            ax_d.set_title(f"{label}  MSE={mse:.2e}", fontsize=20)
        ax_d.set_xlabel("x (px)", fontsize=18)
        ax_d.tick_params(labelsize=16)

    fname = f"saed_mp-134_{zl}.png"
    plt.savefig(os.path.join(OUT, fname), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  {fname}")

# ── Zn individual SAED ──
print("\n=== HCP Zn SAED ===")
for hkl, zl in ZN_ZONES:
    raw = ase_surface(bulk_zn, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(raw)
    rep = gs * (4, 4, 10)
    try:
        saed = simulate_saed(rep)
    except:
        print(f"  ({zl}) FAILED")
        continue
    cell = np.array(gs.cell)
    off = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))

    fig, ax = plt.subplots(figsize=(10, 10))
    ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    ax.set_title(f"Zn ({zl}) — Gram–Schmidt", fontsize=28, fontweight="bold", pad=15)
    ax.set_xlabel("x (pixels)", fontsize=24)
    ax.set_ylabel("y (pixels)", fontsize=24)
    ax.tick_params(labelsize=20)
    ax.text(0.5, -0.07, f"{len(gs)} atoms  |  off-diag = {off:.2e}",
            ha="center", va="top", transform=ax.transAxes, fontsize=20)

    fname = f"saed_zn_{zl}.png"
    plt.savefig(os.path.join(OUT, fname), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  {fname}")

# ── Indexed SAED ──
print("\n=== Indexed SAED ===")
for zl, hkl in [("110", (1,1,0)), ("101", (1,0,1))]:
    raw = ase_surface(bulk_al, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(raw)
    rep = gs * (4, 4, 10)
    saed = simulate_saed(rep)
    spots, dists = detect_spots(saed)
    cy = saed.shape[0] // 2

    fig, axes = plt.subplots(1, 2, figsize=(18, 9))
    fig.subplots_adjust(wspace=0.12, left=0.04, right=0.98, top=0.92, bottom=0.07)

    ax_img = axes[0]
    ax_img.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    for s in spots[:8]:
        ax_img.plot(s[1], s[0], "ro", ms=8, fillstyle="none", mew=2.5)
    ax_img.set_title(f"Al ({zl}) — indexed spots", fontsize=24, fontweight="bold", pad=12)
    ax_img.set_xlabel("x (pixels)", fontsize=22)
    ax_img.set_ylabel("y (pixels)", fontsize=22)
    ax_img.tick_params(labelsize=18)

    ax_sp = axes[1]
    dx = spots[:8, 1] - cy
    dy = spots[:8, 0] - cy
    d_short = np.sqrt(dx**2 + dy**2)
    ax_sp.bar(range(len(d_short)), d_short, color="#2196F3", width=0.6)
    ax_sp.set_xlabel("Spot index", fontsize=22)
    ax_sp.set_ylabel("Distance from centre (px)", fontsize=22)
    ax_sp.set_title("Spot distances", fontsize=24, fontweight="bold", pad=12)
    ax_sp.tick_params(labelsize=18)
    for i in range(min(4, len(dx))):
        ax_sp.text(i, d_short[i]+2, f"({dx[i]:.0f},{dy[i]:.0f})", ha="center", fontsize=16)

    if len(d_short) >= 4 and dy[0] != 0:
        ratio = abs(dx[0] / dy[0])
        ax_sp.text(0.95, 0.05, f"dx/dy = {ratio:.3f}\nTheory: √2 ≈ 1.414\nDev: {abs(ratio-1.414)/1.414*100:.1f}%",
                   ha="right", va="bottom", transform=ax_sp.transAxes, fontsize=18,
                   bbox=dict(boxstyle="round,pad=0.3", facecolor="#f5f5f5", edgecolor="#ddd"))

    fig.suptitle(f"FCC Al ({zl}) — Gram–Schmidt SAED", fontsize=26, y=1.02)
    fname = f"saed_indexed_{zl}.png"
    plt.savefig(os.path.join(OUT, fname), dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  {fname}")

print(f"\nDone. All figures in {OUT}/")
