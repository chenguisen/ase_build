#!/usr/bin/env python3
"""Generate figures + data for Micron paper.
Uses same SAED post-processing pipeline as simulate_saed_comparison.py
(Gaussian blur, normalisation, power transform 0.4, background + noise).
References findings from ../results/abtem_nonorthogonal_analysis.html.
"""
import os, sys, json, warnings
from pathlib import Path

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.ndimage import gaussian_filter, zoom

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 14, "axes.labelsize": 16, "axes.titlesize": 18,
    "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 14,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})

import abtem
from ase.build import surface as ase_surface
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from orthogonalize import orthogonalize_gs
from materials import fetch_bulk

OUT = os.path.join(BASE, "paper")
os.makedirs(OUT, exist_ok=True)


def simulate_saed(atoms, energy_kev=300, image_size=512,
                  sampling=0.05, slice_thickness=2.0, device="gpu",
                  spot_sigma=4.0, background_level=0.02, noise_level=0.015,
                  seed=42):
    """SAED with same post-processing pipeline as simulate_saed_comparison.py."""
    abtem.config.set({"device": device, "fft": "numpy"})
    potential = abtem.Potential(atoms, slice_thickness=slice_thickness,
                                 sampling=sampling)
    plane_wave = abtem.PlaneWave(energy=energy_kev * 1e3)
    exit_wave = plane_wave.multislice(potential)
    exit_wave.compute()
    dp = exit_wave.diffraction_patterns()
    dp_cpu = dp.copy()
    dp_cpu.array = dp_cpu.array.get()
    max_angle = 35.0
    cropped = dp_cpu.crop(max_angle=max_angle)
    raw = np.asarray(cropped.array).squeeze().astype(float)

    # Resize
    if raw.shape[0] != image_size or raw.shape[1] != image_size:
        raw = zoom(raw.astype(float),
                   (image_size / raw.shape[0], image_size / raw.shape[1]),
                   order=1)

    # Gaussian blur (matches simulate_saed_comparison.py)
    if spot_sigma > 0:
        raw = gaussian_filter(raw, sigma=spot_sigma)

    # Normalise
    mn, mx = float(raw.min()), float(raw.max())
    if mx > mn:
        raw = (raw - mn) / (mx - mn)
    else:
        raw = np.zeros_like(raw)

    # Power transform (saed_config: saed_visualization_transform_power=0.4)
    raw = np.power(np.clip(raw, 1e-12, 1.0), 0.4)

    # Background + noise
    np.random.seed(seed)
    raw = raw * (1.0 - background_level) + background_level
    if noise_level > 0:
        raw += np.random.normal(0.0, noise_level, raw.shape)
    raw = np.clip(raw, 0.0, 1.0)

    return raw


def measure_cell(slab):
    cell = np.array(slab.cell, dtype=float)
    return {
        "atoms": len(slab),
        "a_A": round(np.linalg.norm(cell[0]), 4),
        "b_A": round(np.linalg.norm(cell[1]), 4),
        "gamma_deg": round(slab.cell.angles()[2], 2),
        "off_diag_A": round(float(np.max(np.abs(cell - np.diag(np.diag(cell))))), 6),
        "v2x_A": round(float(cell[1, 0]), 6),
        "cell_diag": [round(float(cell[i,i]), 4) for i in range(3)],
    }


# ═══════ 1. FCC Al ═══════
print("=" * 60)
print("FCC Al")
bulk_al, _ = fetch_bulk("mp-134")

al_cases = [((1,1,0), "110"), ((1,0,1), "101"), ((1,1,2), "112"), ((2,1,1), "211")]
data_al = {}

for hkl, zl in al_cases:
    raw = ase_surface(bulk_al, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(raw)
    try:
        ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(ab, tuple):
            ab = ab[0]
    except Exception as e:
        print(f"  abTEM orthogonalize_cell failed for ({zl}): {e}")
        ab = raw

    rep_gs = gs * (4, 4, 10)
    try:
        rep_ab = ab * (4, 4, 10)
        ab_ok = True
    except:
        rep_ab = None
        ab_ok = False

    saed_gs = simulate_saed(rep_gs)
    if rep_ab is not None:
        try:
            saed_ab = simulate_saed(rep_ab)
            mse = float(np.mean((saed_gs - saed_ab)**2))
        except Exception as e:
            print(f"  SAED abTEM failed for ({zl}): {e}")
            saed_ab = None
            mse = None
    else:
        saed_ab = None
        mse = None

    data_al[zl] = {
        "raw": raw, "gs": gs, "ab": ab,
        "cell_raw": measure_cell(raw),
        "cell_gs": measure_cell(gs),
        "cell_ab": measure_cell(ab) if ab_ok else None,
        "saed_gs": saed_gs, "saed_ab": saed_ab,
        "mse": mse,
    }
    print(f"  ({zl}): raw={measure_cell(raw)['atoms']}at (off={measure_cell(raw)['off_diag_A']:.2f}) "
          f"GS={measure_cell(gs)['atoms']}at abTEM={measure_cell(ab)['atoms']}at "
          f"MSE={mse:.2e}" if mse else f"  ({zl}): raw={measure_cell(raw)['atoms']}at GS={measure_cell(gs)['atoms']}at")


# ═══════ 2. HCP Zn ═══════
print("\nHCP Zn")
bulk_zn, _ = fetch_bulk("mp-79")

zn_cases = [((1,1,0), "110"), ((1,0,1), "101"), ((0,0,1), "001"), ((1,0,0), "100")]
data_zn = {}

for hkl, zl in zn_cases:
    raw = ase_surface(bulk_zn, hkl, layers=3, periodic=True)
    gs = orthogonalize_gs(raw)
    rep_gs = gs * (4, 4, 10)
    saed = simulate_saed(rep_gs)
    data_zn[zl] = {"raw": raw, "gs": gs, "cell": measure_cell(gs), "saed": saed}
    print(f"  ({zl}): {measure_cell(gs)['atoms']}at, {measure_cell(gs)['a_A']:.2f} x {measure_cell(gs)['b_A']:.2f}")


# ═══════ Figure 1: FCC Al — consistent SAED for equivalent zone axes ═══════
print("\nFigure 1...")
fig1, axes1 = plt.subplots(1, 2, figsize=(12, 5.5))
for ci, zl in enumerate(["110", "101"]):
    ax = axes1[ci]
    saed = data_al[zl]["saed_gs"]
    cell = data_al[zl]["cell_gs"]
    ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    ax.set_title(f"Al ({zl}) — Gram–Schmidt", fontsize=18, fontweight="bold")
    ax.set_xlabel("x (pixels)", fontsize=16)
    ax.set_ylabel("y (pixels)", fontsize=16)
    ax.tick_params(labelsize=14)
    # Add cell info
    info = (f"{cell['atoms']} atoms  |  "
            f"a={cell['a_A']:.3f}, b={cell['b_A']:.3f}  |  "
            f"off={cell['off_diag_A']:.1e}")
    ax.text(0.5, -0.12, info, transform=ax.transAxes, ha="center",
            fontsize=12, color="#333")
fig1.suptitle("Al (FCC) — Gram–Schmidt: identical SAED for equivalent zone axes",
              fontsize=18, y=1.02)
fig1.tight_layout(rect=[0, 0, 1, 0.96])
fig1.savefig(os.path.join(OUT, "fig1_al_comparison.png"), dpi=300)
plt.close(fig1)
print("  Saved fig1_al_comparison.png")


# ═══════ Figure 2: HCP Zn — GS preserves zone-axis differences ═══════
print("Figure 2...")
fig2, axes2 = plt.subplots(1, 2, figsize=(12, 5.5))
for ci, zl in enumerate(["110", "101"]):
    ax = axes2[ci]
    saed = data_zn[zl]["saed"]
    cell = data_zn[zl]["cell"]
    ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    ax.set_title(f"Zn ({zl}) — Gram–Schmidt", fontsize=18, fontweight="bold")
    ax.set_xlabel("x (pixels)", fontsize=16)
    ax.set_ylabel("y (pixels)", fontsize=16)
    ax.tick_params(labelsize=14)
    info = f"{cell['atoms']} atoms  |  a={cell['a_A']:.3f}, b={cell['b_A']:.3f}"
    ax.text(0.5, -0.12, info, transform=ax.transAxes, ha="center",
            fontsize=12, color="#333")
fig2.suptitle("Zn (HCP) — Gram–Schmidt preserves genuine zone-axis differences",
              fontsize=18, y=1.02)
fig2.tight_layout(rect=[0, 0, 1, 0.96])
fig2.savefig(os.path.join(OUT, "fig2_zn_verification.png"), dpi=300)
plt.close(fig2)
print("  Saved fig2_zn_verification.png")


# ═══════ Save data ═══════
table_data = []
for zl in ["110", "101"]:
    d = data_al[zl]
    cg = d["cell_gs"]
    ca = d["cell_ab"]
    table_data.append({
        "crystal": "Al_FCC", "zone": zl,
        "atoms_raw": d["cell_raw"]["atoms"],
        "atoms_GS": cg["atoms"],
        "atoms_abTEM": ca["atoms"] if ca else None,
        "a_GS": cg["a_A"], "b_GS": cg["b_A"],
        "a_abTEM": ca["a_A"] if ca else None,
        "b_abTEM": ca["b_A"] if ca else None,
        "off_diag_raw": d["cell_raw"]["off_diag_A"],
        "off_diag_GS": cg["off_diag_A"],
        "saed_mse": d["mse"],
    })
for zl in ["110", "101"]:
    d = data_zn[zl]
    c = d["cell"]
    table_data.append({
        "crystal": "Zn_HCP", "zone": zl,
        "atoms_raw": measure_cell(d["raw"])["atoms"],
        "atoms_GS": c["atoms"],
        "a_GS": c["a_A"], "b_GS": c["b_A"],
        "off_diag_raw": measure_cell(d["raw"])["off_diag_A"],
        "off_diag_GS": c["off_diag_A"],
    })

with open(os.path.join(OUT, "quantitative_data.json"), "w") as f:
    json.dump(table_data, f, indent=2)

print(f"\nData saved. Table:")
print(f"{'Crystal':8s} {'Zone':6s} {'raw_at':4s} {'GS_at':4s} {'abTEM_at':6s} {'off_raw':8s} {'off_GS':8s} {'MSE':10s}")
print("-" * 58)
for d in table_data:
    if d["crystal"] == "Al_FCC":
        m = f"{d['saed_mse']:.2e}" if d.get("saed_mse") else "N/A"
        ab = f"{d['atoms_abTEM']}" if d['atoms_abTEM'] else "FAIL"
        print(f"{'Al':8s} {d['zone']:6s} {d['atoms_raw']:4d} {d['atoms_GS']:4d} {ab:>6s} "
              f"{d['off_diag_raw']:8.2f} {d['off_diag_GS']:8.2e} {m:>10s}")
    else:
        print(f"{'Zn':8s} {d['zone']:6s} {d['atoms_raw']:4d} {d['atoms_GS']:4d} {'—':>6s} "
              f"{d['off_diag_raw']:8.2f} {d['off_diag_GS']:8.2e} {'—':>10s}")

print(f"\nAll outputs saved to {OUT}/")
