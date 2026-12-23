# postbiotic-lta-audit

An audit of what the public sequence record can and cannot say about
lipoteichoic acid D-alanylation, and the analysis behind

> Nguyen TTM, Kim H, Kim H-G, Chung DK, Yi T-H.
> *Lipoteichoic acid as a test case for what the genome cannot specify
> in postbiotics.* Submitted to **Microbial Biotechnology** (Opinion).

Every number in the manuscript and its supplement is reproducible from this
repository. No new sequence and no new laboratory measurement were generated:
the analysis runs on RefSeq assemblies that were already deposited and on
substitution values that were already published.

## Layout

    config/               species list and every calling threshold
    scripts/              the screen, in the order it runs
    scripts/literature/   the PubMed sweep and lipoprotein predictor
    figures/              one script per figure, plus the published PNGs
    data/tables/          the supplementary tables the manuscript cites

## What the screen asks

Not what the D-alanine substitution level of a strain is — that is a
physiological state and the sequence does not carry it — but whether a strain
has any means of removing D-alanine at all. The question divides into three
tests: is the removal enzyme present, can it reach its substrate, and how
conserved are the residues that hold that substrate.

## What it found

The screen covers **every RefSeq assembly held for the target taxa, with no
per-species cap**: 11,230 assemblies, of which 9,483 are lactic acid bacterial
genomes from 31 species under the revised taxonomy.

| | |
|---|---|
| `dltE` undetected | 30.3% of genomes (95% CI 29.4–31.3) |
| no extracytoplasmic removal predicted | 50.1% (49.1–51.1) |
| threshold sensitivity, bit score 90 → 130 | 25.5% → 44.4% absent |
| unique DltE sequences | 807, covering 7,602 genomes |
| conservation: catalytic / substrate-contact | 99.9% / 22.8% |
| species with no published substitution value | 20 of 31 (5,268 genomes) |
| species ≥95% in one localization class | 27 of 31 |

## Running it

    pip install -r requirements.txt
    python scripts/01_collect_accessions.py
    python scripts/02_layer1_presence.py       # resumable; writes data/layer1.jsonl
    python scripts/03_layer2_localization.py   # set runtime.contact_email first
    python scripts/04_layer3_contacts.py
    python scripts/05_aggregate.py             # writes Tables S6a–b
    python scripts/06_dispersion_test.py       # writes Table S4c

Steps 1 to 5 take several hours and need network access to NCBI and EBI. Step 6
does not: it runs in seconds from `data/tables/TableS1_structure_map.csv` and
`data/figdata.json`, both included here, so the test reported in Section 4 of
the manuscript can be checked without rerunning anything.

## Figures

    python figures/make_figures.py            # everything, in order

or one at a time:

    python figures/fig1_concept.py                          # Figure 1
    python figures/fig3_process_and_record.py               # Figure 3
    python figures/fig4_reporting_set.py                    # Figure 4
    python figures/figS1_figS2_scores_and_contacts.py       # Figures S1, S2
    python figures/figS1_score_distribution.py              # Figure S1, final
    python figures/figS3_mprf.py                            # Figure S3
    python figures/figS4_figS5_localization_and_record.py   # Figures S4, S5
    python figures/figS5_strain_record.py                   # Figure S5, final
    python figures/graphical_abstract.py                    # graphical abstract

Two of the scripts draw a pair of panels and are followed by a script that
redraws one of the pair in its final form, so `make_figures.py` runs them in
that order. Figure 2 of the manuscript is a structural schematic that was not
drawn in code and is not reproduced here.

The PNGs in `figures/` are the files submitted with the manuscript. Re-running a
script reproduces the same figure, but text metrics depend on the matplotlib
version and the fonts installed, so line breaks and the tight bounding box can
shift by a few per cent against the submitted file.

## Calling criteria and their limits

Every cut-off lives in `config/thresholds.yaml`. Nothing is hard-coded in the
scripts; if you find a hard-coded threshold, it is a bug, and the commit history
of that file is the record of what was called and when.

Two limits are stated rather than buried. The criteria were derived from a pilot
scan of 110 complete genomes, so they were fixed before the expanded scan but not
before any genome had been seen; the pre-registration record, with the eight prior
predictions and what became of each, is Methods S2 of the manuscript supplement.
And the localization call is a prediction from sequence topology, not a
measurement: Section 3 of the manuscript states the experiment that would test it.

## Data provenance

`data/tables/TableS1_structure_map.csv` compiles published measurements of
lipoteichoic acid structure; each row carries its primary source. The other
tables are outputs of the screen. The JSON files under `data/` are derived from
those tables and are regenerated, never edited by hand.

Supplementary tables follow the manuscript's numbering:

| file | manuscript |
|---|---|
| `TableS1_structure_map.csv` | Table S1, published structural record |
| `TableS2_anchor_evidence.csv` | Table S2, anchor evidence |
| `TableS3_per_species_localization.csv` | Table S3, per-species classification |
| `TableS4c_dispersion_strains.csv` | Table S4c, the twelve strains of the dispersion test |
| `TableS6a_per_genome.csv` | Table S6a, per-genome calls |
| `TableS6b_per_species_all_taxa.csv` | Table S6b, per-species totals |
| `TableS6c_unique_dltE_contacts.csv` | Table S6c, the 807 unique DltE sequences |
| `TableS6d_accessions.csv` | Table S6d, every accession screened |

## Citing this repository

The release that accompanies the submitted manuscript is archived on Zenodo.
Cite the DOI rather than this URL, so that the version you used is the version
a reader gets.

    https://doi.org/10.5281/zenodo.22719721

That DOI resolves to the most recent version. The release that accompanies the
submitted manuscript is v1.3.0, the complete census; its own version DOI is
shown on that release page.

`CITATION.cff` above carries the same information in machine-readable form;
GitHub renders it under "Cite this repository".

## Licence

MIT, see `LICENSE`. The supplementary tables under `data/tables/` are
compilations from the published literature; the sources for each row are given
in the manuscript's supplementary material.
