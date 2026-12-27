"""Generate LaTeX tables for the RAEO robustness report."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path


LABELS_TEX = {
    "Al (fcc)": "Al (fcc)",
    "Cu (fcc)": "Cu (fcc)",
    "Fe (bcc)": "Fe (bcc)",
    "W (bcc)": "W (bcc)",
    "Si (diamond)": "Si (diamond)",
    "Ge (diamond)": "Ge (diamond)",
    "GaAs (zincblende)": "GaAs (zincblende)",
    "ZnS (zincblende)": "ZnS (zincblende)",
    "NaCl (rocksalt)": "NaCl (rocksalt)",
    "MgO (rocksalt)": "MgO (rocksalt)",
    "CaF2 (fluorite)": "CaF$_2$ (fluorite)",
    "CeO2 (fluorite)": "CeO$_2$ (fluorite)",
    "CsCl (CsCl-type)": "CsCl (CsCl-type)",
    "SrTiO3 (perovskite)": "SrTiO$_3$ (perovskite)",
    "Mg (hcp)": "Mg (hcp)",
    "Ti (hcp)": "Ti (hcp)",
    "Zn (hcp)": "Zn (hcp)",
    "ZnO (wurtzite)": "ZnO (wurtzite)",
    "GaN (wurtzite)": "GaN (wurtzite)",
    "beta-Sn (bct)": "$\\beta$-Sn (bct)",
    "TiO2 (rutile)": "TiO$_2$ (rutile)",
    "Bi (A7, rhombohedral)": "Bi (A7, rhombohedral)",
    "P orthorhombic (P1 model)": "P orthorhombic (P1 model)",
    "P monoclinic (P1 model)": "P monoclinic (P1 model)",
    "P triclinic (P1 model)": "P triclinic (P1 model)",
}


def tex(label):
    return LABELS_TEX.get(label, label.replace("_", "\\_"))


def write(path, text):
    path.write_text(text, encoding="utf-8")


def result_table(rows, label, caption, total):
    lines = [
        "\\begin{table}[H]",
        "\\centering",
        f"\\caption{{{caption}}}",
        f"\\label{{{label}}}",
        "\\scriptsize",
        "\\setlength{\\tabcolsep}{3.5pt}",
        "\\begin{tabular}{lrrrrrr}",
        "\\toprule",
        "Structure & $N_{\\le5}$ & $N_{14}$ & $N_{20}$ & Ref. & max $D$ & max atoms \\\\",
        "\\midrule",
    ]
    for r in rows:
        lines.append(
            f"{tex(r['label'])} & {r['exact_at_5']} & {r['fallback_at_14']} & "
            f"{r['fallback_at_20']} & {r['refused']} & {r['max_index']} & {r['max_atoms']} \\\\"
        )
    lines += [
        "\\bottomrule",
        "\\end{tabular}",
        "\\end{table}",
        "",
    ]
    return "\n".join(lines)


def main():
    summary = json.loads(
        Path("revision/data/raeo_robustness_summary.json").read_text(encoding="utf-8")
    )
    out = Path("revision/robustness_tables")
    out.mkdir(parents=True, exist_ok=True)
    breadth = summary["by_structure_breadth"]
    real = [r for r in breadth if r["family"] == "real"]
    synth = [r for r in breadth if r["family"] == "synthetic"]
    hi = summary["by_structure_highindex"]
    meta = summary["metadata"]

    write(
        out / "breadth_real.tex",
        result_table(
            real,
            "tab:rb-breadth-real",
            "Breadth suite: 22 real crystals and all 49 canonical orientations with "
            "$|h|,|k|,|l|\\le2$. Counts are slabs whose minimal exact orthogonal pair was "
            "found at $N\\le5$, first added at $N=14$, first added at $N=20$, or still "
            "refused within $N\\le20$. Max $D$ and max atoms refer to the returned exact cells.",
            49,
        ),
    )
    write(
        out / "breadth_synthetic.tex",
        result_table(
            synth,
            "tab:rb-breadth-synth",
            "Breadth suite: three one-atom P1 stress lattices. Same columns as Table~\\ref{tab:rb-breadth-real}. "
            "Refusals here indicate that no exact orthogonal pair was found within $N\\le20$; "
            "they are the documented RAEO output for oblique lattices where no such pair was found within the tested bound.",
            49,
        ),
    )
    write(
        out / "highindex.tex",
        result_table(
            hi,
            "tab:rb-highindex",
            "High-index suite: twelve real crystals and all 145 canonical orientations "
            "with $|h|,|k|,|l|\\le3$. Counts and columns are as in Table~\\ref{tab:rb-breadth-real}.",
            145,
        ),
    )

    # Crystal-system summary over unique slabs.
    systems = summary["by_system_unique"]
    labels = {
        "cubic": "cubic",
        "hexagonal": "hexagonal",
        "tetragonal": "tetragonal",
        "rhombohedral": "rhombohedral",
        "orthorhombic": "orthorhombic",
        "monoclinic": "monoclinic",
        "triclinic": "triclinic",
    }
    counts_by_system = Counter(
        v["system"] for v in meta["structures"].values()
    )
    lines = [
        "\\begin{table}[H]",
        "\\centering",
        "\\caption{Crystal-system summary over the unique breadth plus high-index slabs "
        "($25\\times49$ low-index slabs plus the 96 additional high-index orientations for "
        "each of the twelve high-index structures; $2377$ unique slabs).}",
        "\\label{tab:rb-system}",
        "\\small",
        "\\begin{tabular}{lrrrrrrr}",
        "\\toprule",
        "System & Structures & Slabs & $N_{\\le5}$ & $N_{14}$ & $N_{20}$ & Ref. & success \\\\",
        "\\midrule",
    ]
    for sys_name in ("cubic", "hexagonal", "tetragonal", "rhombohedral", "orthorhombic", "monoclinic", "triclinic"):
        c = systems[sys_name]
        success = 100.0 * c["exact_within_20"] / c["n"] if c["n"] else 0.0
        lines.append(
            f"{labels[sys_name]} & {counts_by_system[sys_name]} & {c['n']} & "
            f"{c['exact_at_5']} & {c['fallback_at_14']} & {c['fallback_at_20']} & "
            f"{c['refused']} & {success:.1f}\\% \\\\"
        )
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    write(out / "by_system.tex", "\n".join(lines))

    # Rotation summary by structure.
    rot = summary["rotation_by_structure"]
    lines = [
        "\\begin{table}[H]",
        "\\centering",
        "\\caption{In-plane rotation invariance. Each selected structure was tested on "
        "13 low-index orientations at rotations of $17^\\circ$ and $43^\\circ$ about $z$; "
        "the rotated slab was restored to the right-handed slab gauge before RAEO. "
        "``Base'' counts the unrotated RAEO results at $N\\le14$; ``same $D$'' counts cases "
        "where both unrotated and rotated calls returned the same minimal index. The last "
        "column counts cases exact in the unrotated call but refused after rotation.}",
        "\\label{tab:rb-rotation}",
        "\\small",
        "\\begin{tabular}{lrrrrrr}",
        "\\toprule",
        "Structure & jobs & Base exact & Rotated exact & same $D$ & diff. $D$ & base$\\to$ref.\\\\",
        "\\midrule",
    ]
    for name in meta["rotation_structures"]:
        r = rot[name]
        base_exact = (
            r["both_exact_same_index"]
            + r["both_exact_different_index"]
            + r["baseline_exact_rotated_refused"]
        )
        rotated_exact = (
            r["both_exact_same_index"]
            + r["both_exact_different_index"]
            + r["baseline_refused_rotated_exact"]
        )
        label = next(x["label"] for x in breadth if x["structure"] == name)
        lines.append(
            f"{tex(label)} & {r['n']} & {base_exact} & {rotated_exact} & "
            f"{r['both_exact_same_index']} & {r['both_exact_different_index']} & "
            f"{r['baseline_exact_rotated_refused']} \\\\"
        )
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    write(out / "rotation.tex", "\n".join(lines))

    # All real-crystal failures in the high-index suite.
    label_map = {r["structure"]: r["label"] for r in breadth}
    failures = [
        f
        for f in summary["failures"]["highindex"]
        if meta["structures"][f["structure"]]["family"] == "real"
    ]
    out_lines = [
        "\\begin{longtable}{lrrrrrr}",
        "\\caption{All real-crystal refusals in the high-index suite ($|h|,|k|,|l|\\le3$). "
        "The last column is the largest bound attempted (20). All listed cells were still "
        "refused; RAEO returned no structure.}\\label{tab:rb-failures}\\\\",
        "\\toprule",
        "Structure & $(h,k,l)$ & in-plane & $a$ (\\AA) & $b$ (\\AA) & $\\gamma$ (deg) & bound \\\\",
        "\\midrule",
        "\\endfirsthead",
        "\\toprule",
        "Structure & $(h,k,l)$ & in-plane & $a$ (\\AA) & $b$ (\\AA) & $\\gamma$ (deg) & bound \\\\",
        "\\midrule",
        "\\endhead",
    ]
    for f in failures:
        g = f["geometry"]
        hkl = ",".join(str(int(v)) for v in f["hkl"])
        out_lines.append(
            f"{tex(label_map[f['structure']])} & ({hkl}) & {g['in_plane_kind']} & "
            f"{g['a_length']:.2f} & {g['b_length']:.2f} & {g['gamma_deg']:.1f} & {f['last_bound']} \\\\"
        )
    out_lines += ["\\bottomrule", "\\end{longtable}", ""]
    write(out / "real_failures.tex", "\n".join(out_lines))

    # abTEM and higher-bound RAEO on the slabs refused by RAEO at N<=20.
    abtem = json.loads(
        Path("revision/data/abtem_on_raeo_failures.json").read_text(encoding="utf-8")
    )
    n30_real = json.loads(
        Path("revision/data/raeo_n30_real_failures.json").read_text(encoding="utf-8")
    )
    n30_synth = json.loads(
        Path("revision/data/raeo_n30_synthetic_failures.json").read_text(encoding="utf-8")
    )
    ab = abtem["records"]
    groups = [
        ("Real high-index", [r for r in ab if r["family"] == "real"]),
        ("P1 models", [r for r in ab if r["family"] == "synthetic"]),
        ("Total", ab),
    ]
    lines = [
        "\\begin{table}[H]",
        "\\centering",
        "\\caption{Slabs refused by RAEO at $N\\le20$: can abTEM 1.1.0 or a higher-bound RAEO "
        "search return an exact cell? Entries are exact/strained for abTEM and exact/refused "
        "for RAEO. abTEM was tested at $N=5,14,20,30,40,50$; only eight results, all at $N=30$, "
        "were exact. Every other abTEM return was an orthogonal strained cell, not an error, "
        "non-orthogonal cell or atom-loss cell.}",
        "\\label{tab:rb-abtem}",
        "\\small",
        "\\begin{tabular}{lrrrrr}",
        "\\toprule",
        "Cases & $n$ & abTEM $N=5$ & abTEM $N\\le50$ & RAEO $N\\le20$ & RAEO $N=30$ \\\\",
        "\\midrule",
    ]
    for label, rows in groups:
        n = len(rows)
        ab_exact = sum(1 for r in rows if r["abtem_exact_bound"])
        ab_strained = n - ab_exact
        if label == "Real high-index":
            r30 = n30_real
        elif label == "P1 models":
            r30 = n30_synth
        else:
            r30 = None
        if r30 is None:
            r30_exact = n30_real["exact"] + n30_synth["exact"]
            r30_ref = n30_real["refused"] + n30_synth["refused"]
        else:
            r30_exact = r30["exact"]
            r30_ref = r30["refused"]
        lines.append(
            f"{label} & {n} & 0/{n} & {ab_exact}/{ab_strained} & 0/{n} & "
            f"{r30_exact}/{r30_ref} \\\\"
        )
    lines += ["\\bottomrule", "\\end{tabular}", "\\end{table}", ""]
    write(out / "abtem_vs_raeo.tex", "\n".join(lines))
    print("wrote", out)


if __name__ == "__main__":
    main()
