# v1.3.0 — the complete census

**2026-12-23.** v1.2.0 screened a sample capped at 500 assemblies per species.
v1.3.0 replaces it with every RefSeq assembly held for the target taxa, with no
cap. Every call was recomputed; none was carried over.

## What changed in the pipeline

- `config/thresholds.yaml` — the per-species sampling cap is removed.
- `scripts/01_collect_accessions.py` — collects every accession for each target
  species instead of the first *n*.

Nothing else in the screen changed: the same bit-score threshold (110), the same
topology predictor, the same contact-residue definition from PDB 8AKH at 4.2 Å,
and the same pre-registered criteria.

## What the numbers became

| | v1.2.0 (capped) | v1.3.0 (census) |
|---|---|---|
| assemblies screened | 9,143 | **11,230** |
| lactic acid bacterial genomes | 7,404 | **9,483** |
| species | 30 | **31** |
| `dltE` undetected | 27.1% | **30.3%** (95% CI 29.4–31.3) |
| no extracytoplasmic removal | 56.6% | **50.1%** (49.1–51.1) |
| threshold sensitivity, bit 90 → 130 | 27.1% → 48.7% | **25.5% → 44.4%** |
| unique DltE sequences | 727 | **807** |
| species with no published value | 19 of 30 | **20 of 31** |

The direction of every conclusion is unchanged. The one number that moved
materially is the share with no predicted removal: on the complete record it is
one half rather than four sevenths, and its confidence interval includes 0.50,
which the manuscript now states rather than rounding past.

## Table and figure numbering

The supplementary tables are renumbered to follow the manuscript as submitted to
*Microbial Biotechnology*: old `TableS3a–e` → `TableS6a–c` and `TableS3` for the
per-species classification, old `TableS4` → `TableS4c`. Figures are now 1–4 in
the main text and S1–S5 in the supplement; the figure scripts are renamed to
match, and the old per-panel scripts for the earlier submission are replaced.

## Journal

The manuscript was submitted to *npj Science of Food* at v1.2.0. It is now an
invited Opinion for *Microbial Biotechnology*. `README.md`, `CITATION.cff` and
`.zenodo.json` are corrected accordingly.
