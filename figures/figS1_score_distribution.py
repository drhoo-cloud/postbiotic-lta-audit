#!/usr/bin/env python3
"""Figure S1, final version.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullFormatter, NullLocator, FixedLocator, FixedFormatter
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
GREY, RED = "#6B6B6B", "#C0392B"
sc = np.array(json.load(open(REPO / "data/figS1_scores.json")))
fig, ax = plt.subplots(figsize=(3.5, 2.8))
ax.hist(sc, bins=np.logspace(np.log10(85), np.log10(900), 46),
        color="#C3CBD8", edgecolor="white", linewidth=0.3)
ax.set_xscale("log"); ax.set_xlim(85, 900)
ax.xaxis.set_minor_locator(NullLocator()); ax.xaxis.set_minor_formatter(NullFormatter())
ax.xaxis.set_major_locator(FixedLocator([100, 200, 400, 800]))
ax.xaxis.set_major_formatter(FixedFormatter(["100", "200", "400", "800"]))
top = ax.get_ylim()[1]
for x, lab, col, ha, xo in ((90, "90", GREY, "right", 0.985), (110, "110", RED, "center", 1.0),
                            (130, "130", GREY, "left", 1.015)):
    ax.axvline(x, color=col, lw=1.1 if x == 110 else 0.7,
               ls="-" if x == 110 else (0, (3, 2)), zorder=3)
    ax.text(x * xo, top * 1.015, lab, ha=ha, va="bottom", fontsize=7,
            color=col, weight="bold" if x == 110 else "normal")
ax.set_xlabel("DltE profile HMM bit score", fontsize=8)
ax.set_ylabel("Genomes", fontsize=8); ax.set_ylim(0, top)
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
