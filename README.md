# Certified orthogonal slabs for multislice simulations

This repository accompanies the revised manuscript *Certified orthogonal slabs for multislice simulations: a rotation-aware integer-supercell method*.

The original submission proposed a hybrid integer-search / Gram--Schmidt fallback. That fallback was removed in this revision because Gram--Schmidt preserves the lattice only when its projection coefficient is an integer. The revised method, rotation-aware exact orthogonalization (RAEO), searches for an exact orthogonal integer pair, builds the supercell, and rigidly rotates it onto the Cartesian axes. It never applies strain or an unguarded projection.

The construction is library-independent: it uses only integer lattice algebra and a rigid rotation. abTEM is used as the programming and SAED validation platform, not as a premise of the method. This is not a claim of priority for rotation-aware orthogonalization: the abTEM tutorial and Dr. Probe's structure-modification dialog (`Auto Orient & Size`) already provide related capabilities; see Section 4.1 of the manuscript and Supplementary Section S8 for the prior art, the pre-rotation control, and what RAEO adds.

## Revised analysis

- `revision/raeo.py` — RAEO implementation and certificate checks.
- `revision/survey.py` — structural audit of 49 low-index slabs each for FCC Al and HCP Zn.
- `revision/saed.py` and `revision/run_saed.py` — raw, unprocessed SAED data.
- `revision/noise_test.py` — near-orthogonal numerical-noise boundary test for abTEM and RAEO.
- `revision/prerotation_test.py` — pre-rotation control: rotate by the RAEO angle, then call abTEM `orthogonalize_cell` on the 38 refused/strained slabs at N=5 and N=14.
- `revision/make_figures.py` — revised figures.
- `revision/data/` — structural survey, key metrics, raw SAED arrays, and logs.
- `revision/data/prerotation_*.json` — pre-rotation control records and summary for abTEM 1.0.9, 1.0.10, 1.0.11, 1.0.12, and 1.1.0.
- `revision/structures/` — CIF files for bulk crystals and selected slabs.
- `revision/original/` — submitted LaTeX files, kept for comparison.
- `paper/ULTRAM-R1-manuscript.pdf` — revised manuscript.
- `paper/ULTRAM-R1-supplementary.pdf` — revised supplementary material.
- `revision_changes.html` — change-tracking record (location, reason, result); maintained locally and not included in the public repository because it quotes reviewer comments.

## Quick reproduction

Use an environment with the versions recorded in the supplementary material. The original analysis ran with Python 3.13.12, NumPy 2.3.5, SciPy 1.18.0, ASE 3.30.0, Matplotlib 3.11.0, and abTEM 1.0.9.

```bash
# Isolated abTEM 1.0.9 install used for the audit
python -m pip install --target .envs/abtem109 abtem==1.0.9
python revision/survey.py --abtem-site .envs/abtem109 --out revision/data/survey_abtem109.json
python revision/run_saed.py --abtem-site .envs/abtem109
python revision/make_figures.py --abtem-site .envs/abtem109
python revision/summarize.py
python revision/noise_test.py --abtem-site .envs/abtem111 --out revision/data/noise_abtem111.json
python revision/prerotation_test.py --abtem-site .envs/abtem109 --out revision/data/prerotation_abtem109.json
```

The abTEM 1.0.10, 1.0.11, 1.0.12, and 1.1.0 surveys used isolated installs of the released wheels. The outputs are in `revision/data/survey_abtem110.json`, `survey_abtem111.json`, `survey_abtem112.json`, and `survey_abtem1100.json`.

## Compatibility note

The top-level `orthogonalize.py` now provides `orthogonalize_raeo`. The old `orthogonalize_gs` name remains only as a deprecated compatibility alias and delegates to RAEO. `orthogonalize_original` is retained for comparison with abTEM and may apply strain.

RAEO also applies a guarded numerical-noise cleanup for off-diagonal components at most `1e-6` relative to the largest cell length, matching the scale of the upstream v1.0.11 guard. Above that threshold it performs the exact integer search and refuses if no exact pair exists; it does not return a strained cell.

## License

The analysis code in this repository is released under the GNU General Public License, version 3 or later (GPL-3.0-or-later); see [LICENSE](LICENSE). abTEM, which the analysis imports, is GPL-3.0. The manuscript text and figures are not covered by this license and remain the copyright of their authors.
