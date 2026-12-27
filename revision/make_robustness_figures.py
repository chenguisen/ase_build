"""Figures for the extended RAEO robustness report."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


COLORS = {
    "exact_at_5": "#2f855a",
    "fallback_at_14": "#2b6cb0",
    "fallback_at_20": "#dd6b20",
    "refused": "#c53030",
    "errors": "#4a5568",
}


def style():
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.5,
            "figure.dpi": 150,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "axes.linewidth": 0.8,
        }
    )


def stacked(ax, rows, total, title, xmax):
    labels = [r["label"].replace("beta-Sn", "β-Sn") for r in rows]
    y = np.arange(len(rows))
    left = np.zeros(len(rows))
    for key, label in [
        ("exact_at_5", "found at N<=5"),
        ("fallback_at_14", "fallback N=14"),
        ("fallback_at_20", "fallback N=20"),
        ("refused", "refused within N<=20"),
        ("errors", "other/error"),
    ]:
        vals = np.array([r[key] for r in rows], dtype=float)
        if vals.sum() == 0:
            continue
        ax.barh(y, vals, left=left, color=COLORS[key], height=0.72, label=label)
        left += vals
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, xmax)
    ax.set_xlabel(f"number of slabs (out of {total} per structure)")
    ax.set_title(title)
    ax.grid(axis="x", color="#e2e8f0", lw=0.6)
    ax.set_axisbelow(True)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def main():
    style()
    out = Path("revision/figures")
    out.mkdir(parents=True, exist_ok=True)
    summary = json.loads(
        Path("revision/data/raeo_robustness_summary.json").read_text(encoding="utf-8")
    )
    data = json.loads(
        Path("revision/data/raeo_robustness.json").read_text(encoding="utf-8")
    )

    breadth = summary["by_structure_breadth"]
    real = [r for r in breadth if r["family"] == "real"]
    synth = [r for r in breadth if r["family"] == "synthetic"]
    fig, ax = plt.subplots(figsize=(9.0, 8.0))
    stacked(ax, real + synth, 49, "", 49)
    ax.axhline(len(real) - 0.5, color="#718096", lw=1.0, ls="--")
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=4,
        frameon=False,
        bbox_to_anchor=(0.5, 0.005),
    )
    fig.subplots_adjust(top=0.93, bottom=0.15)
    fig.suptitle(
        "Extended breadth suite: RAEO success and refusal across crystal structures",
        y=0.995,
    )
    fig.savefig(out / "robustness_breadth.png")
    plt.close(fig)

    hi = summary["by_structure_highindex"]
    fig, ax = plt.subplots(figsize=(8.2, 4.8))
    stacked(ax, hi, 145, "High-index suite: |h|,|k|,|l| <= 3", 145)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.28), ncol=5, frameon=False)
    fig.savefig(out / "robustness_highindex.png")
    plt.close(fig)

    # Unique slabs: high-index record supersedes the matching breadth record.
    unique = {}
    for r in data["records"]:
        if r["suite"] == "breadth":
            unique[(r["structure"], tuple(r["hkl"]))] = r
    for r in data["records"]:
        if r["suite"] == "highindex":
            unique[(r["structure"], tuple(r["hkl"]))] = r
    exact = [r for r in unique.values() if r.get("status") == "exact"]
    idx = np.array([r["effective"]["index"] for r in exact])
    atoms = np.array([r["effective"]["n_atoms"] for r in exact])
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.6), layout="constrained")
    bins = [1, 2, 3, 3, 5, 10, 20, max(21, int(idx.max()))]
    labels = ["1", "2", "3", "4-5", "6-10", "11-20", ">20"]
    counts = [
        int(np.sum(idx == 1)),
        int(np.sum(idx == 2)),
        int(np.sum(idx == 3)),
        int(np.sum((idx >= 4) & (idx <= 5))),
        int(np.sum((idx >= 6) & (idx <= 10))),
        int(np.sum((idx >= 11) & (idx <= 20))),
        int(np.sum(idx > 20)),
    ]
    ax1.bar(labels, counts, color="#2b6cb0")
    ax1.set_yscale("log")
    ax1.set_ylabel("number of exact slabs (log scale)")
    ax1.set_xlabel("minimal integer index D")
    ax1.set_title("Index distribution (unique exact slabs)")
    for x, v in enumerate(counts):
        ax1.text(x, v * 1.12, str(v), ha="center", va="bottom", fontsize=7)
    ax1.set_ylim(0.7, max(counts) * 2.4)
    ax1.grid(axis="y", color="#e2e8f0", lw=0.6)
    ax1.set_axisbelow(True)

    fam = np.array([summary["metadata"]["structures"][r["structure"]]["family"] for r in exact])
    for label, color in [("real", "#2b6cb0"), ("synthetic", "#dd6b20")]:
        mask = fam == label
        ax2.scatter(idx[mask], atoms[mask], s=12, alpha=0.55, color=color, label=label, edgecolors="none")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel("minimal integer index D")
    ax2.set_ylabel("returned atoms")
    ax2.set_title("Exact-cell cost: atoms versus index")
    ax2.grid(color="#e2e8f0", lw=0.5)
    ax2.set_axisbelow(True)
    ax2.legend(frameon=False, fontsize=8)
    fig.savefig(out / "robustness_scaling.png")
    plt.close(fig)
    print("wrote robustness figures to", out)


if __name__ == "__main__":
    main()
