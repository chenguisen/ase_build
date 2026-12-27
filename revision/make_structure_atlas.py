"""Build the complete structural atlas for the abTEM 1.1.0 and RAEO rows.

The atlas covers all 49 Al and 49 Zn slabs for each method.  abTEM 1.1.0
returns exact cells for all 49 Al slabs and for 27 of the 49 Zn slabs; the
remaining 22 Zn slabs are full-atom strained approximations.  RAEO is
evaluated with N <= 14 and returns an exact cell for all 98 slabs.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from ase.build import bulk, surface

EXACT = "#2f855a"
STRAINED = "#805ad5"
REFUSED = "#c53030"
ATOM_COLORS = {"Al": "#2b6cb0", "Zn": "#2c7a7b"}


def fmt_hkl(hkl) -> str:
    return "(" + ",".join(("\u2212" + str(-v) if v < 0 else str(v)) for v in hkl) + ")"


def read_survey(path: Path):
    data = json.loads(path.read_text(encoding="utf-8"))
    out = {}
    for crystal, records in data["crystals"].items():
        out[crystal] = {tuple(r["hkl"]): r for r in records}
    return data, out


def build_entries(host, crystal, records, method, abtem, raeo, order):
    entries = []
    for hkl in order:
        if hkl not in records:
            raise RuntimeError(f"missing survey record for {crystal} {hkl}")
        raw = surface(host, hkl, layers=3, periodic=True)
        rec = records[hkl]
        if method == "abtem":
            expected_status = rec["abtem"]["status"]
            try:
                out = abtem.orthogonalize_cell(raw.copy(), max_repetitions=5)
                if isinstance(out, tuple):
                    out = out[0]
            except Exception:
                if expected_status != "error":
                    raise
                entries.append({"hkl": hkl, "atoms": None, "status": "refused"})
                continue
            if expected_status == "error":
                raise RuntimeError(f"abTEM 1.1.0 unexpectedly returned {hkl}")
            if expected_status == "exact_integer_supercell":
                status = "exact"
            elif expected_status == "strained":
                status = "strained"
            else:
                raise RuntimeError(f"unexpected abTEM 1.1.0 status for {hkl}: {expected_status}")
            if len(out) != rec["abtem"]["n_atoms"]:
                raise RuntimeError(f"atom-count mismatch for {hkl}")
            entries.append({"hkl": hkl, "atoms": out, "status": status})
        else:
            r = raeo(raw.copy(), max_repetitions=14)
            if r is None:
                raise RuntimeError(f"RAEO N<=14 failed for {crystal} {hkl}")
            expected = rec["raeo"].get("n_atoms")
            if expected is None:
                expected = rec["raeo_n14"]["n_atoms"]
            if len(r.atoms) != expected:
                raise RuntimeError(f"RAEO atom-count mismatch for {hkl}")
            entries.append({"hkl": hkl, "atoms": r.atoms, "status": "exact"})
    return entries


def counts(entries):
    return {s: sum(e["status"] == s for e in entries) for s in ("exact", "strained", "refused")}


def draw_panel(ax, entry, crystal, marker_size):
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    hkl_text = fmt_hkl(entry["hkl"])
    if entry["status"] == "refused":
        ax.set_facecolor("#fff5f5")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal", adjustable="box")
        ax.add_patch(Rectangle((0.12, 0.18), 0.76, 0.64, fill=False,
                               ls=(0, (3, 2)), lw=0.8, ec=REFUSED))
        ax.text(0.5, 0.5, "refused", ha="center", va="center",
                fontsize=5.3, color=REFUSED, fontweight="bold")
        ax.text(0.02, 0.97, hkl_text, transform=ax.transAxes, ha="left", va="top",
                fontsize=5.0, color="#2d3748",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.80, pad=0.4))
        return

    atoms = entry["atoms"]
    cell = np.asarray(atoms.cell, dtype=float)
    pos = atoms.get_positions()
    corners = np.array([
        [0.0, 0.0],
        [cell[0, 0], cell[0, 1]],
        [cell[0, 0] + cell[1, 0], cell[0, 1] + cell[1, 1]],
        [cell[1, 0], cell[1, 1]],
        [0.0, 0.0],
    ])
    status = entry["status"]
    if status == "exact":
        ec, bg = EXACT, "white"
    else:
        ec, bg = STRAINED, "#faf7ff"
    ax.set_facecolor(bg)
    ax.plot(corners[:, 0], corners[:, 1], color=ec, lw=0.70, zorder=2)
    ax.scatter(pos[:, 0], pos[:, 1], s=marker_size, color=ATOM_COLORS[crystal],
               edgecolors="none", zorder=3)
    ax.set_aspect("equal", adjustable="box")
    lo = np.minimum(corners.min(axis=0), pos[:, :2].min(axis=0))
    hi = np.maximum(corners.max(axis=0), pos[:, :2].max(axis=0))
    pad = 0.08 * max(1e-9, float(np.max(hi - lo)))
    ax.set_xlim(lo[0] - pad, hi[0] + pad)
    ax.set_ylim(lo[1] - pad, hi[1] + pad)

    ax.text(0.02, 0.97, hkl_text, transform=ax.transAxes, ha="left", va="top",
            fontsize=5.0, color="#2d3748",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.80, pad=0.4))
    count_label = f"{len(atoms)} at" + ("\nstrained" if status == "strained" else "")
    ax.text(0.98, 0.03, count_label, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=4.5, color=ec, linespacing=0.9,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.3))


def build_atlas_figure(entries, crystal, method, out, label):
    from revision.make_figures import style

    style()
    fig, axes = plt.subplots(7, 7, figsize=(6.75, 7.15))
    fig.subplots_adjust(left=0.012, right=0.988, top=0.875, bottom=0.012,
                        wspace=0.16, hspace=0.26)
    c = counts(entries)
    crystal_name = "FCC Al" if crystal == "Al" else "HCP Zn"
    if method == "abtem":
        title = f"abTEM 1.1.0  |  {crystal_name}  (49 slabs)"
    else:
        title = f"RAEO (N \u2264 14)  |  {crystal_name}  (49 slabs)"
    sub = f"{c['exact']} exact, {c['strained']} strained, {c['refused']} refused"
    fig.text(0.5, 0.985, title, ha="center", va="top", fontsize=10.0,
             fontweight="bold", color="#1a365d")
    fig.text(0.5, 0.958, sub, ha="center", va="top", fontsize=7.2, color="#4a5568")
    handles = []
    if c["exact"]:
        handles.append(Line2D([0], [0], color=EXACT, lw=1.4, label="exact"))
    if c["strained"]:
        handles.append(Line2D([0], [0], color=STRAINED, lw=1.4, label="strained"))
    if c["refused"]:
        handles.append(Line2D([0], [0], color=REFUSED, lw=1.2, ls=(0, (3, 2)),
                              label="refused (no cell)"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.935),
               ncol=3, frameon=False, fontsize=6.6, handlelength=1.6,
               columnspacing=1.1, borderaxespad=0.0)

    for ax, entry in zip(axes.ravel(), entries):
        n = len(entry["atoms"]) if entry["atoms"] is not None else 0
        marker = 4.2 if n <= 30 else 2.9
        draw_panel(ax, entry, crystal, marker)
    fig.savefig(out / f"{label}.png", dpi=300, facecolor="white", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--abtem-site", required=True)
    parser.add_argument("--out", default="revision/figures")
    parser.add_argument("--survey", default="revision/data/survey_abtem1100.json")
    args = parser.parse_args()

    sys.path.insert(0, args.abtem_site)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

    import abtem
    from revision.raeo import orthogonalize_raeo
    from revision.survey import canonical_indices

    if abtem.__version__ != "1.1.0":
        raise RuntimeError(f"this atlas requires abTEM 1.1.0, found {abtem.__version__}")
    order = canonical_indices()
    if len(order) != 49:
        raise RuntimeError("expected 49 canonical slabs")

    data, records = read_survey(Path(args.survey))
    if data.get("abtem_version") != "1.1.0":
        raise RuntimeError("survey JSON is not the abTEM 1.1.0 survey")

    hosts = {
        "Al": bulk("Al", "fcc", a=4.05, cubic=True),
        "Zn": bulk("Zn", "hcp", a=2.665, c=4.947),
    }
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    expected = {
        ("abtem", "Al"): {"exact": 49, "strained": 0, "refused": 0},
        ("abtem", "Zn"): {"exact": 27, "strained": 22, "refused": 0},
        ("raeo", "Al"): {"exact": 49, "strained": 0, "refused": 0},
        ("raeo", "Zn"): {"exact": 49, "strained": 0, "refused": 0},
    }
    labels = {
        ("abtem", "Al"): "figS3_atlas_abtem1100_Al",
        ("abtem", "Zn"): "figS4_atlas_abtem1100_Zn",
        ("raeo", "Al"): "figS5_atlas_raeo_Al",
        ("raeo", "Zn"): "figS6_atlas_raeo_Zn",
    }
    for method in ("abtem", "raeo"):
        for crystal in ("Al", "Zn"):
            entries = build_entries(hosts[crystal], crystal, records[crystal], method,
                                    abtem, orthogonalize_raeo, order)
            c = counts(entries)
            if c != expected[(method, crystal)]:
                raise RuntimeError(f"{method} {crystal} counts {c} != {expected[(method, crystal)]}")
            build_atlas_figure(entries, crystal, method, out, labels[(method, crystal)])
            print(method, crystal, c, "->", labels[(method, crystal)] + ".png", flush=True)


if __name__ == "__main__":
    main()
