#!/usr/bin/env python3
"""Figure 4.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, pathlib, textwrap
import pathlib
REPO = pathlib.Path(__file__).resolve().parent.parent
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
apply_figure_style(sizes=(11, 10, 9))
INK = "#222222"
W, H = 6.65, 3.15
fig = plt.figure(figsize=(W, H))
bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, 1); bg.set_ylim(0, 1); bg.axis("off")
BANDS = [("Every lot", "#1F5F59", "#E4F0EE", 0.665, 0.300,
          [("D-alanine substitution", "per mol backbone phosphate"),
           ("Lipoprotein burden", "control run, and its result")]),
         ("Batch record", "#2F7F78", "#EBF5F3", 0.355, 0.270,
          [("Process window",
            "pH \u00b7 salt \u00b7 cultivation \u00b7 inactivation \u00b7 solvent \u00b7 medium \u00b7 harvest")]),
         ("Once per process", "#6FA8A2", "#F2F8F7", 0.030, 0.285,
          [("Anchor composition", "sugars, with fatty acids"),
           ("Glycosyl substitution", "per mol backbone phosphate"),
           ("Chain length", "mean repeat units")])]
X0, X1, GAP, PAD = 0.228, 0.988, 0.013, 0.019
NAME, SUB, BAND = 9.5, 8.5, 10.0
for title, col, fc, y, h, cards in BANDS:
    bg.add_patch(FancyBboxPatch((0.012, y), 0.200, h,
                                boxstyle="round,pad=0.003,rounding_size=0.010", fc=col, ec="none"))
    bg.text(0.112, y + h / 2, "\n".join(textwrap.wrap(title, 9)), ha="center", va="center",
            fontsize=BAND, weight="bold", color="white", linespacing=1.2)
    n = len(cards); cw = (X1 - X0 - GAP * (n - 1)) / n
    for k, (name, sub) in enumerate(cards):
        cx = X0 + k * (cw + GAP)
        bg.add_patch(FancyBboxPatch((cx, y), cw, h,
                                    boxstyle="round,pad=0.003,rounding_size=0.010",
                                    fc=fc, ec=col, lw=1.0))
        nch = lambda pt: max(12, int((cw * W - 2.3 * PAD * W) / (0.50 * pt / 72.0)))
        bg.text(cx + PAD, y + h * 0.63, "\n".join(textwrap.wrap(name, nch(NAME))),
                ha="left", va="center", fontsize=NAME, weight="bold", color=col, linespacing=1.2)
        bg.text(cx + PAD, y + h * 0.25, "\n".join(textwrap.wrap(sub, nch(SUB))),
                ha="left", va="center", fontsize=SUB, color=INK, linespacing=1.3)
# Shows: Figure 4: the reporting set for a lipoteichoic acid ingredient, arranged by how often each item is revisited. Every lot carries D-alanine substitution per mol backbone phosphate and a lipoprotein control; the batch record carries the process window; three structural layers are characterized once per process.
# Methods:
# 1. The six items are those of Table 1 of the earlier draft; units are abbreviated to the key words and the methods are given in the caption and in Supplementary Table S7.
# 2. The bands are the reporting cadence and use the same three tints as the preview box of Figure 1, so the two figures read as a pair.
# Changed: type sizes raised from 8.5/8/7 pt to 10/9.5/8.5 pt and the height from 2.75 to 3.15 in; content unchanged.
fig.savefig("figure4_reporting_set.png", dpi=400)
check_figure(fig, "figure4_reporting_set.png", final_width_in=6.65, min_pt=8.5)
plt.close(fig)
