#!/usr/bin/env python3
"""Figures S1 and S2 (S1 is then redrawn by figS1_score_distribution.py).

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter, NullLocator
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
NAVY, RED, GREY = "#2F4B7C", "#C0392B", "#6B6B6B"

sc = np.array(json.load(open(REPO / "data/figS1_scores.json")))
fig, ax = plt.subplots(figsize=(3.5, 2.8))
ax.hist(sc, bins=np.logspace(np.log10(85), np.log10(900), 46),
        color="#C3CBD8", edgecolor="white", linewidth=0.3)
ax.set_xscale("log")
ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_minor_formatter(NullFormatter())
ax.set_xticks([100, 200, 400, 800]); ax.set_xticklabels(["100", "200", "400", "800"])
top = ax.get_ylim()[1]
for x, lab, col in ((90, "90", GREY), (110, "110", RED), (130, "130", GREY)):
    ax.axvline(x, color=col, lw=1.1 if x == 110 else 0.7,
               ls="-" if x == 110 else (0, (3, 2)), zorder=3)
    ax.text(x, top * 1.015, lab, ha="center", va="bottom", fontsize=7,
            color=col, weight="bold" if x == 110 else "normal")
ax.set_xlabel("DltE profile HMM bit score", fontsize=8)
ax.set_ylabel("Genomes", fontsize=8); ax.set_xlim(85, 900); ax.set_ylim(0, top)
ax.text(0.97, 0.95, f"{len(sc):,} hits at \u2265 90\n112 from 90 to 110\n1,264 from 110 to 130",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.6, color=GREY, linespacing=1.35)
# Shows: Figure S1: histogram of DltE profile HMM bit scores on a log score axis, genomes up, with the 90, 110 and 130 thresholds marked. 6,222 hits score 90 or more; only 112 fall between 90 and 110 and 1,264 between 110 and 130, against a main mode near 200 and a second near 830.
# Methods:
# 1. Every assembly carried through the census screen was searched with the DltE profile HMM; the best hit per genome at a bit score of 90 or more is one count.
# 2. The solid line marks the primary detection threshold of 110 used throughout; the dashed lines mark the 90 and 130 sensitivity bounds.
# 3. The score axis is logarithmic so that the three thresholds are separable; counts in the annotation are taken from the same scores that are plotted.
fig.savefig("FigureS1_score_distribution.png", dpi=400)
check_figure(fig, "FigureS1_score_distribution.png", final_width_in=3.5, min_pt=6.5)
plt.close(fig)

d = json.load(open(REPO / "data/figS2_data.json"))
RES = ['Ser128', 'Tyr213', 'Tyr338', 'Gly348', 'His347', 'Arg345', 'Leu349', 'Leu127']
v = [d["cons"][r] for r in RES]
fig, ax = plt.subplots(figsize=(3.5, 2.9))
cols = [NAVY] * 4 + [RED] * 4
ax.bar(range(8), v, width=0.66, color=cols, zorder=3)
for i, (val, c) in enumerate(zip(v, cols)):
    ax.text(i, val + 2.5, f"{val:.1f}%" if val < 60 else f"{val:.0f}%",
            ha="center", va="bottom", fontsize=6.6, color=c, weight="bold")
ax.axvline(3.5, color="#9AA3AD", lw=0.7, ls=(0, (3, 2)), zorder=2)
ax.set_xticks(range(8)); ax.set_xticklabels(RES, fontsize=6.6, rotation=38, ha="right")
ax.set_ylabel("Conservation (%)", fontsize=8); ax.set_ylim(0, 152)
ax.set_yticks([0, 25, 50, 75, 100])
ax.set_xlabel(f"{d['n']} unique DltE proteins", fontsize=7, color=GREY, labelpad=4)
ax.text(1.5, 150, f"catalytic / scaffold\nmean {d['cat_mean']}%", ha="center", va="top",
        fontsize=6.8, color=NAVY, weight="bold", linespacing=1.3)
ax.text(5.5, 150, f"substrate contact\nmean {d['sub_mean']}%", ha="center", va="top",
        fontsize=6.8, color=RED, weight="bold", linespacing=1.3)
# Shows: Figure S2: bar chart of residue conservation in DltE, conservation up, the eight contact residues across. The four catalytic and scaffold residues average 99.9 per cent and the four substrate-contact residues 22.8 per cent, from 41.1 per cent at His347 down to 11.9 per cent at Leu127, across 807 unique proteins.
# Methods:
# 1. The eight residues are those within 4.2 Angstrom of the bound backbone fragment in the solved DltE structure, PDB 8AKH; their contact distances are given in the caption.
# 2. Conservation is the share of the 807 unique DltE sequences from the census screen carrying the same residue as the solved structure, counted once per unique sequence.
# 3. The first four are the catalytic and scaffold residues, the last four the substrate-contact residues; the dashed line separates the two groups.
fig.savefig("FigureS2_contact_residues.png", dpi=400)
check_figure(fig, "FigureS2_contact_residues.png", final_width_in=3.5, min_pt=6.5)
plt.close(fig)
