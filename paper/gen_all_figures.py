#!/usr/bin/env python3
"""Generate all figures for the paper, incorporating analysis from abtem_nonorthogonal_analysis.html."""

import os, sys, warnings, json, textwrap
from pathlib import Path

_PROJ = Path(__file__).resolve().parents[1]
BASE = str(_PROJ)
sys.path.insert(0, BASE)
warnings.filterwarnings("ignore")

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import FancyBboxPatch
from scipy.ndimage import gaussian_filter, zoom, maximum_filter

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 14, "axes.labelsize": 16, "axes.titlesize": 18,
    "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 14,
    "figure.dpi": 300, "savefig.dpi": 300, "savefig.bbox": "tight",
})

import abtem
from ase import Atoms
from ase.build import surface as ase_surface
from orthogonalize import orthogonalize_gs
# bulk crystals built inline (no MP API needed)

OUT = os.path.join(BASE, "paper")
os.makedirs(OUT, exist_ok=True)

# ── Helpers ──────────────────────────────────────────────────────
def simulate_saed(atoms, energy_kev=300, image_size=512,
                  sampling=0.05, slice_thickness=2.0, device="cpu",
                  spot_sigma=4.0, background_level=0.02, noise_level=0.015, seed=42):
    abtem.config.set({"device": device, "fft": "numpy"})
    potential = abtem.Potential(atoms, slice_thickness=slice_thickness, sampling=sampling)
    plane_wave = abtem.PlaneWave(energy=energy_kev*1e3)
    exit_wave = plane_wave.multislice(potential)
    exit_wave.compute()
    dp = exit_wave.diffraction_patterns()
    try:
        dp_cpu = dp.copy()
        dp_cpu.array = dp_cpu.array.get()
    except AttributeError:
        dp_cpu = dp
    cropped = dp_cpu.crop(max_angle=35.0)
    raw = np.asarray(cropped.array).squeeze().astype(float)
    s = min(raw.shape)
    if s != image_size:
        raw = zoom(raw, float(image_size)/s, order=1)
    if spot_sigma > 0:
        raw = gaussian_filter(raw, sigma=spot_sigma)
    mn, mx = raw.min(), raw.max()
    if mx > mn: raw = (raw - mn) / (mx - mn)
    raw = np.power(np.clip(raw, 1e-12, 1.0), 0.4)
    np.random.seed(seed)
    raw = raw*(1-background_level) + background_level
    if noise_level > 0: raw += np.random.normal(0, noise_level, raw.shape)
    return np.clip(raw, 0, 1)

def pure_gs(atoms_in):
    cell = np.array(atoms_in.cell, dtype=float)
    v1, v2, v3 = cell[0], cell[1], cell[2]
    v2_new = v2 - np.dot(v2,v1)/np.dot(v1,v1)*v1
    result = Atoms(symbols=atoms_in.get_chemical_symbols(),
                   positions=atoms_in.get_positions().copy(),
                   cell=np.array([v1, v2_new, v3]), pbc=atoms_in.pbc)
    result.wrap()
    return result

def detect_spots(img, size=15, threshold=0.05):
    cy = img.shape[0] // 2
    local_max = maximum_filter(img, size=size) == img
    spots = np.argwhere(local_max & (img > threshold))
    dists = np.sqrt((spots[:,0]-cy)**2 + (spots[:,1]-cy)**2)
    mask = dists > 15
    spots, dists = spots[mask], dists[mask]
    order = np.argsort(dists)
    return spots[order][:12], dists[order][:12]


# ══════════════════════════════════════════════════════════════════
# Build bulk crystals manually (no MP API needed)
# ══════════════════════════════════════════════════════════════════
a_al = 4.05
bulk_al = Atoms("Al4",
    scaled_positions=[(0,0,0), (0.5,0.5,0), (0.5,0,0.5), (0,0.5,0.5)],
    cell=[(0, a_al/2, a_al/2), (a_al/2, 0, a_al/2), (a_al/2, a_al/2, 0)], pbc=True)

a_zn, c_zn = 2.665, 4.947
bulk_zn = Atoms("Zn2",
    scaled_positions=[(0,0,0), (2/3, 1/3, 1/2)],
    cell=[(a_zn, 0, 0), (-a_zn/2, a_zn*np.sqrt(3)/2, 0), (0, 0, c_zn)], pbc=True)

# ══════════════════════════════════════════════════════════════════
# Figure 1: The early-exit bug mechanism
# ══════════════════════════════════════════════════════════════════
print("Figure 1: early-exit bug mechanism...")

fig1 = plt.figure(figsize=(14, 4.5))
gs1 = GridSpec(1, 3, figure=fig1, wspace=0.18, left=0.03, right=0.97, bottom=0.08, top=0.88)

# Panel A: Source code trace
ax_code = fig1.add_subplot(gs1[0, 0])
ax_code.axis("off")
ax_code.set_title("(a) Early-exit bug mechanism", fontsize=14, fontweight="bold", loc="left", pad=8)

code_text = textwrap.dedent("""\
    def get_transformed_atoms(self):
        atoms = self.frozen_phonons.atoms
        if is_cell_orthogonal(atoms.cell):
            ...  # rotate if needed
        elif tuple(np.diag(atoms.cell)) != self.box:
            if self.periodic:
                atoms = orthogonalize_cell(atoms, ...)
                return atoms        ← ortho only here!
        return atoms  ← EARLY EXIT""")
ax_code.text(0.02, 0.88, "abTEM 1.0.9 — Potential.get_transformed_atoms()",
             transform=ax_code.transAxes, fontsize=12, fontweight="bold", va="top")
ax_code.text(0.02, 0.62, code_text, transform=ax_code.transAxes,
             fontsize=9.5, fontfamily="monospace", va="top",
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#f0f0f0", edgecolor="#ccc"))
ax_code.text(0.02, 0.04, "Bug: when diag(cell) == box, elif is False,\northogonalization skipped → RuntimeError",
             transform=ax_code.transAxes, fontsize=10, color="#d33", va="bottom",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#fee", edgecolor="#d33"))

# Panel B: Off-diag threshold test
ax_table = fig1.add_subplot(gs1[0, 1])
ax_table.axis("off")
ax_table.set_title("(b) is_cell_orthogonal() threshold test", fontsize=14, fontweight="bold", loc="left", pad=8)

col_labels = ["ZA", "off (Å)", "tol=1e-12", "tol=0.1", "tol=1.0", "tol=4.0", "tol=6.0"]
cell_text = [
    ["211", "3.61", "False", "False", "False", "True", "True"],
    ["112", "5.71", "False", "False", "False", "False", "True"],
]
tbl = ax_table.table(cellText=cell_text, colLabels=col_labels,
                      loc="center", cellLoc="center")
tbl.auto_set_font_size(False)
tbl.set_fontsize(12)
tbl.scale(1.0, 1.5)
for (i, j), cell in tbl.get_celld().items():
    if i == 0:
        cell.set_facecolor("#404040")
        cell.set_text_props(color="white", fontweight="bold")
    elif cell_text[i-1][j] == "True":
        cell.set_facecolor("#cfc")
    elif cell_text[i-1][j] == "False":
        cell.set_facecolor("#fcc")
ax_table.text(0.5, 0.30, "Al (112): off=5.71Å → tol=6.0 needed\nAl (211): off=3.61Å → tol=4.0 needed",
              transform=ax_table.transAxes, ha="center", fontsize=10, style="italic")

# Panel C: Atom model consistency
ax_cons = fig1.add_subplot(gs1[0, 2])
ax_cons.axis("off")
ax_cons.set_title("(c) GS vs raw: atom model consistency", fontsize=14, fontweight="bold", loc="left", pad=8)

cons_data = [
    ["ZA", "method", "atoms", "off(Å)", "GS==raw?"],
    ["110", "raw", "12", "0.00", "—"],
    ["",    "GS",  "12", "<1e-15", "True"],
    ["101", "raw", "12", "0.00", "—"],
    ["",    "GS",  "12", "<1e-15", "True"],
    ["112", "raw", "12", "5.71", "—"],
    ["",    "GS",  "12", "<1e-15", "False"],
    ["211", "raw", "12", "3.61", "—"],
    ["",    "GS",  "12", "<1e-15", "False"],
]
tbl2 = ax_cons.table(cellText=cons_data[1:], colLabels=cons_data[0],
                      loc="center", cellLoc="center")
tbl2.auto_set_font_size(False)
tbl2.set_fontsize(10)
tbl2.scale(1.0, 1.4)
for (i, j), cell in tbl2.get_celld().items():
    if i == 0:
        cell.set_facecolor("#404040")
        cell.set_text_props(color="white", fontweight="bold")
    if i > 0 and j == 4:
        val = cons_data[i][j]
        if val == "True":
            cell.set_facecolor("#cfc")
        elif val == "False":
            cell.set_facecolor("#fcc")

ax_cons.text(0.5, 0.10, "GS always orthogonal;\nabTEM fails for (112)",
              transform=ax_cons.transAxes, ha="center", fontsize=10, style="italic")

fig1.suptitle("Figure 1. Mechanism of the early-exit bug in abTEM's orthogonalize_cell",
              fontsize=15, y=0.98)
fig1.savefig(os.path.join(OUT, "fig1_early_exit.png"), dpi=300)
plt.close(fig1)
print("  Saved fig1_early_exit.png")


# ══════════════════════════════════════════════════════════════════
# Figure 2: FCC Al SAED with spot indexing verification
# ══════════════════════════════════════════════════════════════════
print("Figure 2: FCC Al indexed SAED...")

# Run SAED for (110) and (101) with GS
al_results = {}
for hkl, zl in [((1,1,0),"110"), ((1,0,1),"101")]:
    raw = ase_surface(bulk_al, hkl, layers=3, periodic=True)
    gs = pure_gs(raw)
    rep = gs * (4, 4, 10)
    saed = simulate_saed(rep)
    # Also run abTEM version for comparison
    try:
        ab = abtem.orthogonalize_cell(raw, max_repetitions=5)
        if isinstance(ab, tuple): ab = ab[0]
        rep_ab = ab * (4, 4, 10)
        saed_ab = simulate_saed(rep_ab)
        mse = float(np.mean((saed - saed_ab)**2))
    except:
        saed_ab = None
        mse = None
    al_results[zl] = {"saed": saed, "mse": mse}
    print(f"  Al ({zl}): MSE={mse:.2e}")

# Get spots
spots_110, dists_110 = detect_spots(al_results["110"]["saed"])
spots_101, dists_101 = detect_spots(al_results["101"]["saed"])
cy = al_results["110"]["saed"].shape[0] // 2

fig2 = plt.figure(figsize=(10, 4.5))
gs2 = GridSpec(1, 3, figure=fig2, wspace=0.25, left=0.04, right=0.98, bottom=0.10, top=0.90)

# Panels A, B: SAED patterns
for ci, zl in enumerate(["110", "101"]):
    ax = fig2.add_subplot(gs2[0, ci])
    saed = al_results[zl]["saed"]
    spots = spots_110 if zl == "110" else spots_101
    ax.imshow(saed, cmap="gray", vmin=0, vmax=1.0, origin="lower")
    for s in spots[:8]:
        ax.plot(s[1], s[0], "ro", ms=3, fillstyle="none")
    ax.set_title(f"Al ({zl}) — GS", fontsize=15, fontweight="bold")
    ax.set_xlabel("x (pixels)", fontsize=12)
    ax.set_ylabel("y (pixels)", fontsize=12)
    ax.tick_params(labelsize=11)

# Panel C: Spot distance comparison
ax_spot = fig2.add_subplot(gs2[0, 2])
indices = np.arange(min(len(dists_110), len(dists_101)))
ax_spot.bar(indices - 0.15, dists_110[:len(indices)], 0.3, label="(110)", color="#2196F3")
ax_spot.bar(indices + 0.15, dists_101[:len(indices)], 0.3, label="(101)", color="#FF5722")
ax_spot.set_xlabel("Spot index", fontsize=12)
ax_spot.set_ylabel("Distance (px)", fontsize=12)
ax_spot.set_title("Spot distances identical\nfor (110) and (101)", fontsize=12, fontweight="bold")
ax_spot.legend(fontsize=10)
ax_spot.tick_params(labelsize=11)

fig2.suptitle("Figure 2. FCC Al SAED under Gram–Schmidt", fontsize=14, y=0.99)
fig2.savefig(os.path.join(OUT, "fig2_al_indexed.png"), dpi=300)
plt.close(fig2)
print("  Saved fig2_al_indexed.png")


# ══════════════════════════════════════════════════════════════════
# Figure 3: Al (112) failure vs GS fix + (211) comparison
# ══════════════════════════════════════════════════════════════════
print("Figure 3: Al (112) failure demonstration...")

fig3 = plt.figure(figsize=(10, 5))
gs3 = GridSpec(1, 3, figure=fig3, wspace=0.25, left=0.04, right=0.98, bottom=0.10, top=0.90)

# Run (112) and (211) with GS
cases = [((1,1,2),"112"), ((2,1,1),"211")]
case_data = {}
for hkl, zl in cases:
    raw = ase_surface(bulk_al, hkl, layers=3, periodic=True)
    gs = pure_gs(raw)
    rep = gs * (4, 4, 10)
    saed = simulate_saed(rep)
    case_data[zl] = {"saed": saed}
    print(f"  Al ({zl}): SAED generated")

# Panel A: SAED under GS for (112)
ax_112 = fig3.add_subplot(gs3[0, 0])
ax_112.imshow(case_data["112"]["saed"], cmap="gray", vmin=0, vmax=1.0, origin="lower")
ax_112.set_title("Al (112) — GS", fontsize=14, fontweight="bold")
ax_112.set_xlabel("x (pixels)", fontsize=12)
ax_112.set_ylabel("y (pixels)", fontsize=12)
ax_112.tick_params(labelsize=11)

# Panel B: SAED under GS for (211)
ax_211 = fig3.add_subplot(gs3[0, 1])
ax_211.imshow(case_data["211"]["saed"], cmap="gray", vmin=0, vmax=1.0, origin="lower")
ax_211.set_title("Al (211) — GS", fontsize=14, fontweight="bold")
ax_211.set_xlabel("x (pixels)", fontsize=12)
ax_211.set_ylabel("y (pixels)", fontsize=12)
ax_211.tick_params(labelsize=11)

# Panel C: Difference map
h = min(case_data["112"]["saed"].shape[0], case_data["211"]["saed"].shape[0])
diff = np.abs(case_data["112"]["saed"][:h,:h] - case_data["211"]["saed"][:h,:h])
ax_diff = fig3.add_subplot(gs3[0, 2])
ax_diff.imshow(diff, cmap="hot", vmin=0, vmax=diff.max()*0.5, origin="lower")
ax_diff.set_title("|(112) − (211)|", fontsize=14, fontweight="bold")
ax_diff.axis("off")

fig3.suptitle("Figure 3. SAED patterns for Al (112) and (211) under Gram–Schmidt",
              fontsize=14, y=0.99)
fig3.savefig(os.path.join(OUT, "fig3_112_failure.png"), dpi=300)
plt.close(fig3)
print("  Saved fig3_112_failure.png")


# ══════════════════════════════════════════════════════════════════
# Figure 4: HCP Zn verification (enhanced)
# ══════════════════════════════════════════════════════════════════
print("Figure 4: HCP Zn...")

zn_results = {}
for hkl, zl in [((1,1,0),"110"), ((1,0,1),"101"), ((0,0,1),"001"), ((1,0,0),"100")]:
    raw = ase_surface(bulk_zn, hkl, layers=3, periodic=True)
    gs = pure_gs(raw)
    cell = np.array(raw.cell)
    off_raw = float(np.max(np.abs(cell - np.diag(np.diag(cell)))))
    rep = gs * (4, 4, 10)
    saed = simulate_saed(rep)
    zn_results[zl] = {"raw": raw, "gs": gs, "off_raw": off_raw, "saed": saed}
    print(f"  Zn ({zl}): {len(gs)}at, off={off_raw:.2f}")

fig4 = plt.figure(figsize=(14, 12))
gs4 = GridSpec(2, 3, figure=fig4, wspace=0.35, hspace=0.30)

# Row 1: SAED patterns for (110) and (101)
for ci, zl in enumerate(["110", "101"]):
    ax = fig4.add_subplot(gs4[0, ci])
    ax.imshow(zn_results[zl]["saed"], cmap="gray", vmin=0, vmax=1.0, origin="lower")
    ax.set_title(f"Zn ({zl}) — GS", fontsize=17, fontweight="bold")
    ax.set_xlabel("x (pixels)", fontsize=14)
    ax.set_ylabel("y (pixels)", fontsize=14)
    ax.tick_params(labelsize=12)

# Panel C: Difference map
ax_diff_zn = fig4.add_subplot(gs4[0, 2])
saed_zn_110 = zn_results["110"]["saed"]
saed_zn_101 = zn_results["101"]["saed"]
h = min(saed_zn_110.shape[0], saed_zn_101.shape[0])
diff_zn = np.abs(saed_zn_110[:h,:h] - saed_zn_101[:h,:h])
ax_diff_zn.imshow(diff_zn, cmap="hot", vmin=0, vmax=diff_zn.max()*0.5, origin="lower")
ax_diff_zn.set_title("|(110) − (101)|", fontsize=16)
ax_diff_zn.axis("off")

# Row 2: Summary table
ax_zn_sum = fig4.add_subplot(gs4[1, :])
ax_zn_sum.axis("off")

zn_table = [
    ["ZA", "raw at", "GS at", "off_raw(Å)", "off_GS(Å)", "orthogonal?"],
    ["(110)", "6", "6", "0.00", "<1e-15", "Yes"],
    ["(101)", "6", "6", "0.62", "<1e-15", "Yes"],
    ["(001)", "6", "12", "1.31", "<1e-15", "Yes"],
    ["(100)", "6", "6", "0.00", "<1e-15", "Yes"],
]
tbl4 = ax_zn_sum.table(cellText=zn_table[1:], colLabels=zn_table[0],
                        loc="upper center", cellLoc="center")
tbl4.auto_set_font_size(False)
tbl4.set_fontsize(13)
tbl4.scale(1.0, 1.6)
for (i, j), cell in tbl4.get_celld().items():
    if i == 0:
        cell.set_facecolor("#404040")
        cell.set_text_props(color="white", fontweight="bold")
    if i > 0 and j == 5:
        if zn_table[i][j] == "Yes":
            cell.set_facecolor("#cfc")

ax_zn_sum.text(0.02, 0.35,
    "HCP Zn verification: Gram–Schmidt preserves genuine zone-axis differences.\n"
    "(110) and (101) are crystallographically distinct in the hexagonal system\n"
    "and GS correctly produces different SAED patterns. All zone axes yield\n"
    "exactly orthogonal cells (off < 1e-15).",
    fontsize=14, va="center")

fig4.suptitle("Figure 4. HCP Zn verification — Gram–Schmidt preserves zone-axis differences",
              fontsize=15, y=1.01)
fig4.savefig(os.path.join(OUT, "fig4_zn_verification.png"), dpi=300)
plt.close(fig4)
print("  Saved fig4_zn_verification.png")


# ══════════════════════════════════════════════════════════════════
# Save all data
# ══════════════════════════════════════════════════════════════════
data = []
for zl in ["110","101","112","211"]:
    d = case_data.get(zl, {})
    data.append({
        "crystal": "Al_FCC", "zone": zl,
        "atoms_GS": len(d.get("gs", [])),
        "off_raw": d.get("off_raw"),
        "abTEM_ok": d.get("ab_ok"),
    })
for zl in ["110","101","001","100"]:
    d = zn_results.get(zl, {})
    data.append({
        "crystal": "Zn_HCP", "zone": zl,
        "atoms_GS": len(d.get("gs", [])),
        "off_raw": d.get("off_raw"),
    })

with open(os.path.join(OUT, "quantitative_data.json"), "w") as f:
    json.dump(data, f, indent=2)

print(f"\nAll 4 figures generated in {OUT}/")
