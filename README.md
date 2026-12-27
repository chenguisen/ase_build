# Certified orthogonal slabs for multislice simulations

This repository accompanies the revised manuscript *Certified orthogonal slabs for multislice simulations: a rotation-aware integer-supercell method*.

The original submission proposed a hybrid integer-search / Gram--Schmidt fallback. That fallback was removed in this revision because Gram--Schmidt preserves the lattice only when its projection coefficient is an integer. The revised method, rotation-aware exact orthogonalization (RAEO), searches for an exact orthogonal integer pair, builds the supercell, and rigidly rotates it onto the Cartesian axes. It never applies strain or an unguarded projection.

The construction is library-independent: it uses only integer lattice algebra and a rigid rotation. abTEM is used as the programming and SAED validation platform, not as a premise of the method. This is not a claim of priority for rotation-aware orthogonalization: the abTEM tutorial and Dr. Probe's structure-modification dialog (`Auto Orient & Size`) already provide related capabilities; see Section 4.1 of the manuscript and Supplementary Section 8 for the prior art, the pre-rotation control, and what RAEO adds.

## Current and historical files

Only `paper/ULTRAM-R1-manuscript.pdf`, `paper/ULTRAM-R1-supplementary.pdf`, `paper/ULTRAM-R1-cover_letter.pdf`, `paper/ULTRAM-R1-highlights.pdf`, and the corresponding LaTeX sources are the current submission files. Other files in `paper/`, including `saed_orthogonalization_zh.tex/.pdf`, `manuscript*.pdf`, `supplementary.tex`, and the old journal PDFs, are historical artifacts of earlier submissions and may describe the abandoned hybrid/GS approach. The top-level scripts and `scripts/` retain the original hybrid/GS code and imports of an older package layout; they are not used by the revised analysis.

## Revised analysis

- `revision/raeo.py` — RAEO implementation and certificate checks.
- `revision/survey.py` — structural audit of 49 low-index slabs each for FCC Al and HCP Zn.
- `revision/saed.py` and `revision/run_saed.py` — raw, unprocessed SAED data.
- `revision/noise_test.py` — near-orthogonal numerical-noise boundary test for abTEM (current 1.1.0 and historical releases) and RAEO.
- `revision/prerotation_test.py` — pre-rotation control: rotate by the RAEO angle, then call abTEM `orthogonalize_cell` on the 38 refused/strained slabs at N=5 and N=14 (`--all-slabs` runs all 98).
- `revision/summarize_prerotation.py` — aggregates the five pre-rotation record files into `prerotation_summary.json`.
- `revision/make_figures.py` — current abTEM 1.1.0 versus RAEO structure figures, the release audit, raw SAED comparison and noise figure.
- `revision/make_structure_atlas.py` — complete 7×7 structural atlas for the abTEM 1.1.0 and RAEO rows (Figures S3–S6); requires the abTEM 1.1.0 environment.
- `revision/broad_robustness.py` — extended RAEO robustness survey across 22 real crystals and three P1 stress lattices (3,147 slab/rotation jobs).
- `revision/summarize_robustness.py`, `make_robustness_figures.py`, `make_robustness_tables.py` — aggregates, figures and LaTeX tables for that report.
- `revision/check_raeo_regression.py` — checks the current RAEO implementation against the original 98-slab Al/Zn survey.
- `revision/abtem_on_raeo_failures.py` — runs abTEM 1.1.0 (N=5 to N=50) on all 153 slabs refused by RAEO at N<=20.
- `revision/raeo_bound_escalation.py` — runs RAEO at a larger bound on the refused slabs (N=30 follow-up).
- `revision/RAEO-robustness-report.pdf` and `.tex` — 13-page technical report on the extended robustness tests (not part of the R1 submission package).
- `revision/data/` — structural survey, key metrics, raw SAED arrays, and logs.
- `revision/data/prerotation_*.json` — pre-rotation control records and summary for abTEM 1.0.9, 1.0.10, 1.0.11, 1.0.12, and 1.1.0.
- `revision/data/prerotation_all_abtem111.json` — full 98-slab pre-rotation control for abTEM 1.0.11 (196 records).
- `revision/structures/` — CIF files for bulk crystals and selected slabs.
- `revision/original/` — submitted LaTeX files, kept for comparison.
- `paper/ULTRAM-R1-manuscript.pdf` — revised manuscript.
- `paper/ULTRAM-R1-supplementary.pdf` — revised supplementary material.
- `revision_changes.html` — change-tracking record (location, reason, result); maintained locally and not included in the public repository because it quotes reviewer comments.

## Reproducing the analysis

The primary environment for the current structure figures, noise test, SAED arrays and figure generation is recorded in `requirements-revision.txt` (Python 3.13.12, NumPy 2.3.5, SciPy 1.18.0, ASE 3.30.0, Matplotlib 3.11.0, abTEM 1.1.0). Install the four older abTEM releases and a dedicated 1.1.0 site into isolated directories so the version-history audit and the current comparisons are not mixed:

```bash
python -m pip install -r requirements-revision.txt
python -m pip install --target .envs/abtem109 abtem==1.0.9
python -m pip install --target .envs/abtem110 abtem==1.0.10
python -m pip install --target .envs/abtem111 abtem==1.0.11
python -m pip install --target .envs/abtem112 abtem==1.0.12
python -m pip install --target .envs/abtem1100 abtem==1.1.0
```

Run the pipeline in this order (the checked-in intermediates are the outputs of the recorded run):

```bash
# 1. structural surveys, one isolated environment per abTEM release
python revision/survey.py --abtem-site .envs/abtem109 --out revision/data/survey_abtem109.json
python revision/survey.py --abtem-site .envs/abtem110 --out revision/data/survey_abtem110.json
python revision/survey.py --abtem-site .envs/abtem111 --out revision/data/survey_abtem111.json
python revision/survey.py --abtem-site .envs/abtem112 --out revision/data/survey_abtem112.json
python revision/survey.py --abtem-site .envs/abtem1100 --out revision/data/survey_abtem1100.json
python revision/summarize.py

# 2. raw SAED arrays and metrics (abTEM 1.1.0; its current defaults are retained)
python revision/run_saed.py --abtem-site .envs/abtem1100

# 3. near-orthogonal numerical-noise tests
python revision/noise_test.py --abtem-site .envs/abtem109 --out revision/data/noise_abtem109.json
python revision/noise_test.py --abtem-site .envs/abtem110 --out revision/data/noise_abtem110.json
python revision/noise_test.py --abtem-site .envs/abtem111 --out revision/data/noise_abtem111.json
python revision/noise_test.py --abtem-site .envs/abtem112 --out revision/data/noise_abtem112.json
python revision/noise_test.py --abtem-site .envs/abtem1100 --out revision/data/noise_abtem1100.json

# 4. pre-rotation controls (38 default-failing slabs; five releases)
python revision/prerotation_test.py --abtem-site .envs/abtem109 --out revision/data/prerotation_abtem109.json
python revision/prerotation_test.py --abtem-site .envs/abtem110 --out revision/data/prerotation_abtem110.json
python revision/prerotation_test.py --abtem-site .envs/abtem111 --out revision/data/prerotation_abtem111.json
python revision/prerotation_test.py --abtem-site .envs/abtem112 --out revision/data/prerotation_abtem112.json
python revision/prerotation_test.py --abtem-site .envs/abtem1100 --out revision/data/prerotation_abtem1100.json
python revision/summarize_prerotation.py

# 5. full 98-slab pre-rotation control (abTEM 1.0.11)
python revision/prerotation_test.py --abtem-site .envs/abtem111 --all-slabs --out revision/data/prerotation_all_abtem111.json

# 6. figures (requires summary.json, raw SAED arrays, and noise_abtem110/1100.json)
python revision/make_figures.py --abtem-site .envs/abtem1100
python revision/make_structure_atlas.py --abtem-site .envs/abtem1100
```

The current structure figures, noise test, SAED arrays and metrics were generated with abTEM 1.1.0; the version-history surveys and pre-rotation controls additionally used the isolated 1.0.9–1.0.12 installations. The outputs are in `revision/data/survey_abtem*.json`, `noise_abtem*.json`, `prerotation_abtem*.json`, and `prerotation_all_abtem111.json`. The abTEM 1.1.0 survey repairs the 16 early-exit cells (49/49 Al and 27/49 Zn exact) but still returns 22 Zn slabs as strained approximations; the structural atlas records every one of these cells in Figures S3–S6. The final SAED arrays and metrics in `revision/data/saed_*` were generated with abTEM 1.1.0. Its defaults (exact free-space propagator; commensurate potential grids and slicing) were retained, so these SAED metrics are not expected to reproduce earlier 1.0.9 values. The package metadata can also be built/installed (`pip install .`), though the audit scripts are intended to be run from the repository root.

## Extended RAEO robustness test (separate report)

`revision/RAEO-robustness-report.pdf` is a separate technical report, not one of the R1 submission files. It extends the test from Al and Zn to 22 real crystals (fcc, bcc, diamond, zincblende, rocksalt, fluorite, CsCl, perovskite, hcp, wurtzite, bct, rutile and A7) plus three one-atom P1 model lattices. It runs all 49 low-index orientations for all 25 structures, all 145 orientations with |h|,|k|,|l| ≤ 3 for 12 real crystals, and 182 in-plane rotation checks: 3,147 jobs in total.

The full run is:

```bash
python revision/broad_robustness.py --workers 10 --out revision/data/raeo_robustness.json
python revision/summarize_robustness.py
python revision/make_robustness_figures.py
python revision/make_robustness_tables.py
python revision/check_raeo_regression.py
python revision/abtem_on_raeo_failures.py --abtem-site .envs/abtem1100
python revision/raeo_bound_escalation.py --family real --bound 30 --out revision/data/raeo_n30_real_failures.json
python revision/raeo_bound_escalation.py --family synthetic --bound 30 --out revision/data/raeo_n30_synthetic_failures.json
cd revision && pdflatex RAEO-robustness-report.tex && cd ..
```

The expanded tests found and fixed an under-sized repetition-patch bug in `revision/raeo.py` for exact pairs with large negative components; `check_raeo_regression.py` confirms that the original 98 Al/Zn slab results (index, atom count, matrix) are unchanged. On the 153 slabs refused by RAEO at N<=20, abTEM 1.1.0 returns strained cells for all 153 at default; even up to N=50 only eight become exact, all of which RAEO also solves at N=30. RAEO at N=30 resolves 37 of the 41 real-crystal refusals (four beta-Sn remain) and none of the 112 P1 refusals. The data are in `revision/data/raeo_robustness.json`, `raeo_robustness_summary.json`, `raeo_regression.json`, `abtem_on_raeo_failures.json` and `raeo_n30_*_failures.json`.

## Compatibility note

The top-level `orthogonalize.py` now provides `orthogonalize_raeo`. The old `orthogonalize_gs` name remains only as a deprecated compatibility alias and delegates to RAEO. `orthogonalize_original` is retained for comparison with abTEM and may apply strain.

RAEO also applies a guarded numerical-noise cleanup for off-diagonal components at most `1e-6` relative to the largest cell length, matching the scale of the upstream v1.0.11 guard. Above that threshold it performs the exact integer search and refuses if no exact pair exists; it does not return a strained cell.

## License

The analysis code in this repository is released under the GNU General Public License, version 3 or later (GPL-3.0-or-later); see [LICENSE](LICENSE). abTEM, which the analysis imports, is GPL-3.0-or-later. The manuscript text and figures are not covered by this license and remain the copyright of their authors.
