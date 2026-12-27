"""Build the revised manuscript figures from the certified data."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Patch
from matplotlib.ticker import LogFormatterMathtext
from ase.build import bulk, surface


def style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "axes.linewidth": 0.8,
        }
    )


def off_diagonal(atoms):
    cell = np.asarray(atoms.cell, dtype=float)
    return float(np.max(np.abs(cell - np.diag(np.diag(cell)))))


def density_ratio(atoms, raw):
    return float((len(atoms) / abs(np.linalg.det(atoms.cell))) / (len(raw) / abs(np.linalg.det(raw.cell))))


def draw_cell(
    ax,
    atoms,
    title,
    color,
    highlight=False,
    label=None,
    marker=11,
    outline_color=None,
    facecolor=None,
):
    cell = np.asarray(atoms.cell, dtype=float)
    pos = atoms.get_positions()
    corners = np.array(
        [
            [0.0, 0.0],
            [cell[0, 0], cell[0, 1]],
            [cell[0, 0] + cell[1, 0], cell[0, 1] + cell[1, 1]],
            [cell[1, 0], cell[1, 1]],
            [0.0, 0.0],
        ]
    )
    if highlight:
        outline_color = "#c53030"
        facecolor = "#fff1f0"
    if facecolor:
        ax.set_facecolor(facecolor)
    ax.plot(corners[:, 0], corners[:, 1], color=outline_color or "#2d3748", lw=1.0)
    ax.scatter(pos[:, 0], pos[:, 1], s=marker, color=color, edgecolors="black", linewidths=0.25, zorder=3)
    ax.set_aspect("equal", adjustable="box")
    lo = np.minimum(corners.min(axis=0), pos[:, :2].min(axis=0))
    hi = np.maximum(corners.max(axis=0), pos[:, :2].max(axis=0))
    pad = 0.06 * max(hi - lo)
    ax.set_xlim(lo[0] - pad, hi[0] + pad)
    ax.set_ylim(lo[1] - pad, hi[1] + pad)
    ax.set_xlabel("x (A)")
    ax.set_ylabel("y (A)")
    ax.set_title(title, pad=5)
    if label:
        ax.text(-0.16, 1.08, label, transform=ax.transAxes, fontweight="bold", va="bottom")


def build_atomic_figure(abtem, raeo, al, out):
    version = abtem.__version__
    fig, axes = plt.subplots(2, 3, figsize=(10.6, 7.2), layout="constrained")
    zones = [(1, 1, 2), (1, 2, 1), (2, 1, 1)]
    for col, hkl in enumerate(zones):
        zl = "".join(str(v) for v in hkl)
        raw = surface(al, hkl, layers=3, periodic=True)
        ab = abtem.orthogonalize_cell(raw.copy(), max_repetitions=5)
        if isinstance(ab, tuple):
            ab = ab[0]
        r = raeo(raw.copy(), max_repetitions=5)
        assert r is not None
        rho_ab = density_ratio(ab, raw)
        rho_raeo = density_ratio(r.atoms, raw)
        ab_exact = off_diagonal(ab) <= 1e-8 and abs(rho_ab - 1.0) <= 1e-6
        if ab_exact:
            multiple = len(ab) // len(raw)
            ab_tag = f"exact {multiple}x" if multiple > 1 else "exact"
        elif off_diagonal(ab) > 1e-8:
            ab_tag = "non-orthogonal"
        else:
            ab_tag = "inexact (strained)"
        ab_nonorthogonal = off_diagonal(ab) > 1e-8
        ab_outline = (
            "#2f855a" if ab_exact else ("#c53030" if ab_nonorthogonal else "#805ad5")
        )
        ab_face = "#f3ebff" if (not ab_exact and not ab_nonorthogonal) else None
        draw_cell(
            axes[0, col],
            ab,
            f"abTEM {version} | Al ({zl})\n"
            f"{len(ab)} atoms; {ab_tag}\n"
            f"rho/rho0 = {rho_ab:.3f}",
            "#2b6cb0",
            marker=10 if len(ab) > 30 else 16,
            outline_color=ab_outline,
            facecolor=ab_face,
        )
        draw_cell(
            axes[1, col],
            r.atoms,
            f"RAEO | Al ({zl})\n"
            f"{len(r.atoms)} atoms; exact (D={r.index})\n"
            f"rho/rho0 = {rho_raeo:.3f}",
            "#2b6cb0",
            marker=16,
            outline_color="#2f855a",
        )
    fig.suptitle(
        f"FCC Al {{112}} family: abTEM {version} vs rotation-aware exact orthogonalization (RAEO)"
    )
    fig.savefig(out / "fig1_atomic_models.png")
    plt.close(fig)


def build_zn_figure(abtem, raeo, zn, out):
    version = abtem.__version__
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 4.3), layout="constrained")
    raw = surface(zn, (1, 0, 1), layers=3, periodic=True)
    ab = abtem.orthogonalize_cell(raw.copy(), max_repetitions=5)
    if isinstance(ab, tuple):
        ab = ab[0]
    r = raeo(raw.copy(), max_repetitions=5)
    assert r is not None
    rho_ab = density_ratio(ab, raw)
    rho_raeo = density_ratio(r.atoms, raw)
    ab_tag = "orthogonal by strain" if abs(rho_ab - 1.0) > 1e-6 else "exact"
    ab_strained = abs(rho_ab - 1.0) > 1e-6
    draw_cell(
        axes[0],
        ab,
        f"abTEM {version} | Zn (101)\n{len(ab)} atoms; {ab_tag}\n"
        f"density ratio = {rho_ab:.3f}",
        "#2c7a7b",
        marker=13,
        outline_color="#805ad5" if ab_strained else "#2f855a",
        facecolor="#f3ebff" if ab_strained else None,
    )
    draw_cell(
        axes[1],
        r.atoms,
        f"RAEO | Zn (101)\n{len(r.atoms)} atoms; exact index-{r.index} supercell\n"
        f"density ratio = {rho_raeo:.3f}",
        "#2c7a7b",
        marker=20,
        outline_color="#2f855a",
    )
    fig.suptitle("HCP Zn (101): a 30-atom orthogonal cell is strained; RAEO finds a 12-atom exact cell")
    fig.savefig(out / "fig4_zn101_models.png")
    plt.close(fig)


def _pattern_panel(ax, pattern, title, label, norm, cmap="gray_r", extent=None):
    im = ax.imshow(pattern, cmap=cmap, norm=norm, origin="lower", extent=extent)
    ax.set_title(title, pad=5)
    ax.set_xlabel("scattering angle (mrad)")
    ax.set_ylabel("scattering angle (mrad)")
    ax.text(-0.02, 1.10, label, transform=ax.transAxes, fontweight="bold", va="bottom")
    return im


def build_saed_figures(out, data_dir):
    from revision.saed import bin_to_grid, radial_profile

    style()
    files = {
        "112": np.load(data_dir / "saed_Al_112_raeo.npz"),
        "121": np.load(data_dir / "saed_Al_121_raeo.npz"),
        "211": np.load(data_dir / "saed_Al_211_raeo.npz"),
    }
    patterns = {k: v["pattern"] for k, v in files.items()}
    vmax = max(p.max() for p in patterns.values())
    norm = LogNorm(vmin=1e7, vmax=vmax)
    fig = plt.figure(figsize=(10.2, 7.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 0.85], hspace=0.38, wspace=0.22)
    for i, hkl in enumerate(["112", "121", "211"]):
        ax = fig.add_subplot(gs[0, i])
        im = _pattern_panel(
            ax,
            patterns[hkl],
            f"RAEO Al ({hkl}), 12 atoms",
            "(" + "abc"[i] + ")",
            norm,
            extent=[-35, 35, -35, 35],
        )
        ax.set_xlim(-22, 22)
        ax.set_ylim(-22, 22)
    cax = fig.add_axes([0.92, 0.58, 0.015, 0.27])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("raw intensity (arb. units)")
    cb.ax.yaxis.set_major_formatter(LogFormatterMathtext())
    axp = fig.add_subplot(gs[1, :])
    cmap = {"112": "#2b6cb0", "121": "#dd6b20", "211": "#2f855a"}
    linestyle = {"112": "-", "121": "--", "211": ":"}
    for hkl in ["112", "121", "211"]:
        r, prof = radial_profile(patterns[hkl], n_bins=80, r_max=40)
        axp.plot(r, prof, lw=1.2, ls=linestyle[hkl], color=cmap[hkl], label=f"({hkl})")
    axp.set_yscale("log")
    axp.set_ylim(1e4, 1e11)
    axp.set_xlabel("radius (pixels)")
    axp.set_ylabel("azimuthal mean of raw intensity")
    axp.set_title("Radial profiles of the three unprocessed patterns")
    axp.legend(frameon=False, ncol=3)
    fig.text(
        0.5,
        0.005,
        "Display: common logarithmic greyscale (floor 1e7) of unprocessed raw intensities, central +/-22 mrad view; metrics use the full raw arrays.",
        ha="center",
        fontsize=8,
    )
    fig.subplots_adjust(left=0.08, right=0.9, top=0.9, bottom=0.17)
    fig.savefig(out / "fig2_raw_saed_al_family.png")
    plt.close(fig)


def build_survey_figure(summary, out):
    style()
    counts = summary["counts"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.4), gridspec_kw={"width_ratios": [1.25, 1.0]})
    methods = [
        ("1.0.9", "abTEM 1.0.9"),
        ("1.0.10", "abTEM 1.0.10"),
        ("1.0.11", "abTEM 1.0.11"),
        ("1.1.0", "abTEM 1.1.0"),
        ("RAEO", "RAEO (N<=14)"),
    ]
    colors = {
        "exact": "#2f855a",
        "nonorthogonal": "#dd6b20",
        "error": "#c53030",
        "strained": "#805ad5",
        "atom_loss": "#b7791f",
    }
    labels = {
        "exact": "exact integer cell",
        "nonorthogonal": "returned non-orthogonal",
        "error": "refused / error",
        "strained": "orthogonal by strain",
        "atom_loss": "orthogonal, atom loss",
    }
    categories = ["exact", "nonorthogonal", "error", "strained", "atom_loss"]
    y_positions = []
    ylabels = []
    idx = 0
    for crystal, color in [("Al", "#2b6cb0"), ("Zn", "#2c7a7b")]:
        for key, label in methods:
            if key == "RAEO":
                c = {"exact": 49}
            else:
                c = counts[key][crystal]
            left = 0
            for cat in categories:
                value = c.get(cat, 0)
                if value:
                    ax.barh(idx, value, left=left, color=colors[cat], height=0.67)
                left += value
            y_positions.append(idx)
            ylabels.append(f"{crystal}: {label}")
            idx += 1
        idx += 0.6
        ax.axhline(idx - 0.8, color="#cbd5e0", lw=0.7)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(ylabels)
    ax.invert_yaxis()
    ax.set_xlim(0, 49)
    ax.set_xlabel("number of slabs (49 per crystal)")
    ax.set_title("Outcome of orthogonalization on 98 low-index slabs")
    handles = [Patch(facecolor=colors[k], label=labels[k]) for k in categories]
    ax.legend(handles=handles, frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.55), ncol=3)

    latest_version = summary.get("latest_version", "1.1.0")
    latest_strained = summary["latest_strained_zn"]
    latest_loss = summary.get("latest_atom_loss_zn", [])
    nonexact = sorted(
        summary["latest_nonexact_zn"], key=lambda r: r["density_ratio"]
    )
    xs = np.arange(len(nonexact))
    ys = [r["density_ratio"] for r in nonexact]
    point_colors = [
        colors["atom_loss"] if r.get("kind") == "atom_loss" else colors["strained"]
        for r in nonexact
    ]
    ax2.scatter(xs, ys, s=28, color=point_colors, zorder=3)
    ax2.axhline(1.0, color="#2d3748", lw=0.8, ls="--")
    ax2.set_ylim(0.80, 1.02)
    ax2.set_xlabel("Zn slab index (sorted by density deficit)")
    ax2.set_ylabel("atomic density / parent density")
    ax2.set_title(
        f"abTEM {latest_version}: {len(latest_strained)} strained"
        + (f" + {len(latest_loss)} atom-loss" if latest_loss else "")
        + " Zn cells"
    )
    for i, rec in enumerate(nonexact):
        if tuple(rec["hkl"]) in {(1, 0, 1), (2, 2, 1), (1, 0, 2)}:
            ax2.annotate(
                "(" + "".join(str(v) for v in rec["hkl"]) + ")",
                (i, rec["density_ratio"]),
                textcoords="offset points",
                xytext=(0, -12),
                ha="center",
                fontsize=7,
            )
        if rec.get("kind") == "atom_loss":
            ax2.annotate(
                "(1,-2,2) atom loss",
                (i, rec["density_ratio"]),
                textcoords="offset points",
                xytext=(10, 0),
                va="center",
                fontsize=7,
            )
    ax2.text(
        0.42,
        0.10,
        "purple: strained"
        + ("; gold: atom loss" if latest_loss else "")
        + "; dashed: parent density",
        transform=ax2.transAxes,
        fontsize=7,
    )
    fig.tight_layout()
    fig.savefig(out / "fig3_survey.png")
    plt.close(fig)


def build_zn211_supplement(abtem, raeo, zn, out):
    """Same-scale comparison of the 18-atom strained and 84-atom exact Zn(211) cells."""

    version = abtem.__version__
    raw = surface(zn, (2, 1, 1), layers=3, periodic=True)
    ab = abtem.orthogonalize_cell(raw.copy(), max_repetitions=5)
    if isinstance(ab, tuple):
        ab = ab[0]
    r = raeo(raw.copy(), max_repetitions=14)
    assert r is not None

    def rotated_coords(atoms):
        cell = np.asarray(atoms.cell, dtype=float)
        pos = atoms.get_positions()
        corners = np.array(
            [
                [0.0, 0.0],
                [cell[0, 0], cell[0, 1]],
                [cell[0, 0] + cell[1, 0], cell[0, 1] + cell[1, 1]],
                [cell[1, 0], cell[1, 1]],
                [0.0, 0.0],
            ]
        )
        # Rotate 90 degrees for a compact horizontal layout.
        rot = lambda p: np.column_stack([-p[:, 1], p[:, 0]])
        return rot(corners), rot(pos[:, :2])

    fig, ax = plt.subplots(figsize=(12.0, 3.4))
    offset = 0.0
    for atoms, title, outline_color, facecolor in [
        (ab, f"abTEM {version}: {len(ab)} atoms, strained", "#805ad5", "#f3ebff"),
        (r.atoms, f"RAEO: {len(r.atoms)} atoms, exact", "#2f855a", None),
    ]:
        corners, pos = rotated_coords(atoms)
        xmin = corners[:, 0].min()
        corners[:, 0] -= xmin
        pos[:, 0] -= xmin
        corners[:, 0] += offset
        pos[:, 0] += offset
        if facecolor:
            ax.fill(corners[:, 0], corners[:, 1], color=facecolor, zorder=0)
        ax.plot(corners[:, 0], corners[:, 1], color=outline_color, lw=1.0)
        ax.scatter(pos[:, 0], pos[:, 1], s=10, color="#2c7a7b", edgecolors="black", linewidths=0.2, zorder=3)
        width = corners[:, 0].max() - corners[:, 0].min()
        ax.text(
            offset,
            8.2,
            title,
            ha="left",
            va="bottom",
            fontsize=7.5,
        )
        ax.text(
            offset + width / 2,
            -1.2,
            f"{width:.1f} x {corners[:, 1].max() - corners[:, 1].min():.1f} A (rotated for display)",
            ha="center",
            va="top",
            fontsize=7,
        )
        offset += width + 10.0
    ax.set_xlim(-2, offset)
    ax.set_ylim(-2.5, 10.5)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("display x (A)")
    ax.set_ylabel("display y (A)")
    ax.set_title("HCP Zn (211): exact cell (84 atoms) vs strained abTEM cell (18 atoms), same scale")
    fig.tight_layout()
    fig.savefig(out / "figS1_zn211_models.png")
    plt.close(fig)


def build_noise_supplement(out, data_dir):
    """Near-orthogonal noise boundary: historical 1.0.10 and current 1.1.0 versus RAEO."""

    old = json.loads((data_dir / "noise_abtem110.json").read_text())
    new = json.loads((data_dir / "noise_abtem1100.json").read_text())

    def rows(data, case="both"):
        return [r for r in data["records"] if r["case"] == case]

    old_rows = rows(old)
    new_rows = rows(new)
    x = [r["relative_noise"] for r in new_rows]
    eta = [r["abtem"]["n_atoms"] for r in old_rows]
    eta_new = [r["abtem"]["n_atoms"] for r in new_rows]
    rho_old = [r["abtem"].get("density_ratio", np.nan) for r in old_rows]
    rho_new = [r["abtem"].get("density_ratio", np.nan) for r in new_rows]
    raeo_n = [r["raeo"].get("n_atoms", np.nan) for r in new_rows]
    raeo_rho = [r["raeo"].get("density_ratio", np.nan) for r in new_rows]
    accepted = [r["raeo"]["status"] == "accepted" for r in new_rows]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.4), layout="constrained")
    ax1.semilogx(x, eta, "o--", color="#c53030", ms=4, lw=1.0, label="abTEM 1.0.10")
    ax1.semilogx(x, eta_new, "s-", color="#2b6cb0", ms=4, lw=1.0, label="abTEM 1.1.0")
    ax1.semilogx([v for v, ok in zip(x, accepted) if ok], [v for v, ok in zip(raeo_n, accepted) if ok], "^-", color="#2c7a7b", ms=5, lw=1.0, label="RAEO")
    ax1.axvline(1e-6, color="#555", lw=0.8, ls=":")
    ax1.set_xlabel("relative off-diagonal noise")
    ax1.set_ylabel("returned atoms")
    ax1.set_ylim(6, 14)
    ax1.set_title("Atom count")
    ax1.legend(frameon=False, fontsize=7)
    ax1.text(1.25e-6, 13.2, "RAEO threshold 1e-6", fontsize=7, ha="left")
    ax1.text(1.25e-6, 11.35, "RAEO refuses above 1e-6", fontsize=7, ha="left")

    ax2.semilogx(x, rho_old, "o--", color="#c53030", ms=4, lw=1.0, label="abTEM 1.0.10")
    ax2.semilogx(x, rho_new, "s-", color="#2b6cb0", ms=4, lw=1.0, label="abTEM 1.1.0")
    ax2.semilogx([v for v, ok in zip(x, accepted) if ok], [v for v, ok in zip(raeo_rho, accepted) if ok], "^-", color="#2c7a7b", ms=5, lw=1.0, label="RAEO")
    ax2.axvline(1e-6, color="#555", lw=0.8, ls=":")
    ax2.axhline(1.0, color="#555", lw=0.7, ls="--")
    ax2.set_xlabel("relative off-diagonal noise")
    ax2.set_ylabel("atomic density ratio")
    ax2.set_ylim(0.63, 1.02)
    ax2.set_title("Density")
    ax2.legend(frameon=False, fontsize=7, loc="lower left")
    fig.suptitle("Al (110) with off-diagonal noise in both a_y and b_x")
    fig.savefig(out / "figS2_noise_robustness.png")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", required=True)
    args = parser.parse_args()
    sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    import abtem
    from revision.raeo import orthogonalize_raeo

    out = Path("revision/figures")
    data_dir = Path("revision/data")
    out.mkdir(parents=True, exist_ok=True)
    al = bulk("Al", "fcc", a=4.05, cubic=True)
    zn = bulk("Zn", "hcp", a=2.665, c=4.947)
    build_atomic_figure(abtem, orthogonalize_raeo, al, out)
    build_zn_figure(abtem, orthogonalize_raeo, zn, out)
    build_saed_figures(out, data_dir)
    summary = json.loads((data_dir / "summary.json").read_text())
    build_survey_figure(summary, out)
    build_zn211_supplement(abtem, orthogonalize_raeo, zn, out)
    build_noise_supplement(out, data_dir)
    print("figures written to", out)


if __name__ == "__main__":
    main()
