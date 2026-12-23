#!/usr/bin/env python3
"""Graphical abstract.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, pathlib
import pathlib
REPO = pathlib.Path(__file__).resolve().parent.parent
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
apply_figure_style(sizes=(12, 11, 10))

W, H = 5.9, 3.40
fig = plt.figure(figsize=(W, H))
bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, 1); bg.set_ylim(0, 1); bg.axis("off")
GEN, PROC, INK, GREY = "#4C6A92", "#C8782A", "#222222", "#6B6B6B"
B1, B2, B3 = "#1F5F59", "#2F7F78", "#6FA8A2"
def rbox(x, y, w, h, ec, fc, ls="-", lw=1.1):
    bg.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.014",
                                fc=fc, ec=ec, lw=lw, ls=ls))

bg.text(0.5, 0.980, "Lipoteichoic acid as a test case for\nwhat the genome cannot specify in postbiotics",
        ha="center", va="top", fontsize=11, weight="bold", color=INK, linespacing=1.3)

# ── left: the gap ──
bg.text(0.012, 0.800, "A specification needs\nthree elements",
        ha="left", va="top", fontsize=8.3, color=INK, linespacing=1.25)
for i, (lab, mark, col, fc, ls) in enumerate(
        [("Progenitor identity", "\u2713", GEN, "#EEF2F7", "-"),
         ("Functional component", "?", PROC, "#FBF1E6", "--"),
         ("Inactivation process", "\u2713", GEN, "#EEF2F7", "-")]):
    y = 0.590 - i * 0.130
    rbox(0.012, y, 0.278, 0.106, col, fc, ls=ls, lw=1.6 if mark == "?" else 1.0)
    bg.text(0.026, y + 0.053, lab, ha="left", va="center", fontsize=7.4,
            weight="bold" if mark == "?" else "normal", color=col)
    bg.text(0.278, y + 0.053, mark, ha="right", va="center",
            fontsize=10 if mark == "?" else 9, weight="bold", color=col)
bg.text(0.151, 0.168, "one is missing", ha="center", va="center",
        fontsize=8.3, weight="bold", color=PROC)

# ── middle: the census, and what it can and cannot give ──
bg.add_patch(FancyArrowPatch((0.302, 0.452), (0.352, 0.452), arrowstyle="-|>",
                             mutation_scale=11, lw=1.4, color=GREY))
bg.text(0.512, 0.800, "D-alanine substitution\non its lipoteichoic acid",
        ha="center", va="top", fontsize=8.3, color=INK, linespacing=1.25)
rbox(0.400, 0.566, 0.224, 0.104, GEN, "#EEF2F7")
bg.text(0.512, 0.636, "Genome", ha="center", va="center", fontsize=9, weight="bold", color=GEN)
bg.text(0.512, 0.594, "capacity", ha="center", va="center", fontsize=8, color=INK)
bg.text(0.512, 0.540, "9,483 genomes \u00b7 31 species\nno removal predicted in 50.1%",
        ha="center", va="top", fontsize=8.0, color=GEN, linespacing=1.35)
rbox(0.400, 0.300, 0.224, 0.104, PROC, "#FBF1E6")
bg.text(0.512, 0.370, "Process", ha="center", va="center", fontsize=9, weight="bold", color=PROC)
bg.text(0.512, 0.328, "the value", ha="center", va="center", fontsize=8, color=INK)
bg.text(0.512, 0.268, "20 of 31 species:\nnever measured", ha="center", va="top",
        fontsize=8.3, weight="bold", color="#8C3A3A", linespacing=1.25)

# ── right: what to state ──
bg.add_patch(FancyArrowPatch((0.636, 0.452), (0.686, 0.452), arrowstyle="-|>",
                             mutation_scale=11, lw=1.4, color=GREY))
bg.text(0.848, 0.800, "State it on the lot", ha="center", va="top", fontsize=8.3, color=INK)
for i, (band, what, col) in enumerate(
        [("Every lot", "substitution,\nlipoprotein control", B1),
         ("Batch record", "the process window", B2),
         ("Once per process", "anchor, substituents,\nchain length", B3)]):
    y = 0.552 - i * 0.158
    bg.add_patch(FancyBboxPatch((0.702, y), 0.286, 0.138,
                                boxstyle="round,pad=0.004,rounding_size=0.014",
                                fc="#EFF6F5", ec=col, lw=1.1))
    bg.add_patch(FancyBboxPatch((0.702, y), 0.068, 0.138,
                                boxstyle="round,pad=0.004,rounding_size=0.014",
                                fc=col, ec=col, lw=1.1))
    bg.text(0.736, y + 0.069, str(i + 1), ha="center", va="center",
            fontsize=10, weight="bold", color="white")
    bg.text(0.786, y + 0.104, band, ha="left", va="center",
            fontsize=8.2, weight="bold", color=col)
    bg.text(0.786, y + 0.042, what, ha="left", va="center",
            fontsize=7.2, color=INK, linespacing=1.22)
bg.text(0.845, 0.048, "no new analytical technology", ha="center", va="center",
        fontsize=7.8, color=GREY, style="italic")

# Shows: Graphical abstract headed with the paper's title: a postbiotic specification needs three elements and the functional component is the one left open; for D-alanine substitution on lipoteichoic acid a screen of 9,483 lactic acid bacterial genomes across 31 species predicts no removal in 50.1 per cent, so the genome gives the capacity while the process sets the value, and 20 of 31 species have never been measured; the answer is a three-band reporting set stated on the lot.
# Methods:
# 1. The three elements are those proposed by the ISAPP 2024 working group, as in Figure 1 of the manuscript.
# 2. The census figures are the screen of every RefSeq assembly held for these taxa with no per-species cap, as reported in Section 2 of the manuscript.
# 3. The three reporting bands and their items are those of Figure 4 of the manuscript; neither figure is reproduced, the two are condensed into one flow for the table of contents.
# Changed: the census block is cut from four lines to two, keeping only the total screened and the headline result, and its type is raised from 6.9 to 8.0 pt; the canvas is 0.2 in shorter and the columns are re-spaced to match.
fig.savefig("graphical_abstract_mbt.png", dpi=400)
check_figure(fig, "graphical_abstract_mbt.png", final_width_in=5.9, min_pt=7.2)
plt.close(fig)
