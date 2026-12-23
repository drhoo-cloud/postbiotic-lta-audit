#!/usr/bin/env python3
"""Figure 3.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
rows = sorted(json.load(open(REPO / "data/fig3b_rows.json")), key=lambda r: -r[1])
FERM, EXTR, STRAIN, GREY, INK = "#2F4B7C", "#C0392B", "#9AA3AD", "#6B6B6B", "#222222"
PANEL_A = [
    ("Growth pH 6.07 \u2192 8.10",      10.7, FERM,   "0.75 \u2192 0.07 mol/mol P"),
    ("Five strains, one method",         3.2, STRAIN, "55 \u2192 17% of units"),
    ("Extraction butanol \u2192 phenol", 2.8, EXTR,   "69 \u2192 ~25% of units"),
    ("NaCl 2 \u2192 100 g/L",            2.4, FERM,   "0.73 \u2192 0.30 mol/mol Gro"),
    ("Heat 52 \u00b0C, 15 min",          2.2, FERM,   "0.67 \u2192 0.30 nmol/mg"),
    ("Two strains, same medium",        1.18, STRAIN, "0.73 vs 0.62 mol/mol Gro"),
]
fig = plt.figure(figsize=(6.65, 7.35))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 2.7], width_ratios=[3.0, 1.0],
                      hspace=0.16, wspace=0.04, left=0.252, right=0.988, top=0.935, bottom=0.062)
ax = fig.add_subplot(gs[0, :])
for i, (lab, fold, col, note) in enumerate(PANEL_A):
    ax.barh(i, fold, height=0.6, color=col)
    ax.text(fold + 0.25, i, f"{fold:g}\u00d7", va="center", ha="left",
            fontsize=7.5, color=col, weight="bold")
    ax.text(fold + 1.75, i, note, va="center", ha="left", fontsize=6.6, color=GREY)
ax.axvline(1, color=INK, lw=0.7, ls=(0, (3, 2)))
ax.set_yticks(range(len(PANEL_A))); ax.set_yticklabels([p[0] for p in PANEL_A])
ax.invert_yaxis(); ax.set_xlim(0, 17.8); ax.set_ylim(len(PANEL_A) - 0.4, -0.55)
ax.set_xticks([0, 2, 4, 6, 8, 10])
ax.set_xlabel("Fold reduction in D-alanine substitution, within one study", fontsize=8)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
ax.legend(handles=[Patch(color=FERM, label="fermentation or inactivation"),
                   Patch(color=EXTR, label="extraction method"),
                   Patch(color=STRAIN, label="strain identity")],
          ncol=3, loc="lower left", bbox_to_anchor=(0.0, 1.02), frameon=False,
          fontsize=7, handlelength=1.1, handleheight=0.8, columnspacing=1.5, handletextpad=0.5)
panel_letter(ax, "a", dx=-0.252, dy=1.28)
axg = fig.add_subplot(gs[1, 0]); axm = fig.add_subplot(gs[1, 1], sharey=axg)
n = len(rows); nomeas = [i for i, r in enumerate(rows) if r[2] == 0]
for i in nomeas:
    for a in (axg, axm):
        a.axhspan(i - 0.5, i + 0.5, color="#F7EBEB", zorder=0, lw=0)
for i, (sp, g, m, tot) in enumerate(rows):
    axg.barh(i, g, height=0.64, color="#C3CBD8" if m == 0 else "#2F4B7C", zorder=2)
    if m: axm.barh(i, m, height=0.64, color="#C0392B", zorder=2)
axg.set_yticks(range(n))
axg.set_yticklabels([r[0] for r in rows], fontsize=7, fontstyle="italic")
axg.invert_yaxis(); axg.set_ylim(n - 0.5, -2.75)
axg.set_xlim(0, 1760); axg.set_xticks([0, 500, 1000, 1500])
axg.set_xlabel("Genomes screened", fontsize=8)
axg.spines["left"].set_visible(False); axg.tick_params(axis="y", length=0)
axm.set_xlim(0, 4.5); axm.set_xticks([0, 2, 4])
axm.set_xlabel("Strains with a\nmeasured value", fontsize=8, linespacing=1.2)
axm.spines["left"].set_visible(False); axm.tick_params(axis="y", length=0, labelleft=False)
axm.text(0, -2.6, f"{len(nomeas)} of {n} species\nhave no measured value",
         ha="left", va="top", fontsize=7, color="#8C3A3A", linespacing=1.25)
panel_letter(axg, "b", dx=-0.252, dy=1.035)
# Shows: Figure 3: (a) fold reduction in D-alanine substitution, six published within-study comparisons of process variables and strain identity; growth pH gives 10.7x, two strains in one medium 1.18x. (b) 31 screened species, genomes screened against strains with a measured value; 20 species have none.
# Methods:
# 1. Panel a: each row is one within-study comparison taken from the primary literature; the fold reduction is the least-stressed condition divided by the most, in that study's own unit, printed beside the bar.
# 2. Panel b, left: genomes carried through the census screen of all RefSeq assemblies for these taxa, with no per-species cap, from the per-species screen output.
# 3. Panel b, right: strains with a published D-alanine substitution value in the structure map, matched to species by epithet; shaded rows are species with no measured value.
fig.savefig("figure3_process_and_record.png", dpi=400)
check_figure(fig, "figure3_process_and_record.png", final_width_in=6.65, min_pt=6.5)
plt.close(fig)
