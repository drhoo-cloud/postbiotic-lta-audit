#!/usr/bin/env python3
"""Figure 1.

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
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
apply_figure_style(sizes=(9, 8, 7))

W, H = 6.65, 3.85
fig = plt.figure(figsize=(W, H))
bg = fig.add_axes([0, 0, 1, 1]); bg.set_xlim(0, 1); bg.set_ylim(0, 1); bg.axis("off")
GEN = "#4C6A92"; PROC = "#C8782A"; OUT = "#2F7F78"; GREY = "#6B6B6B"; INK = "#222222"
B1, B2, B3 = "#1F5F59", "#2F7F78", "#6FA8A2"
def rbox(x, y, w, h, ec, fc, ls="-", lw=1.2):
    bg.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.012",
                                fc=fc, ec=ec, lw=lw, ls=ls))

bg.text(0.015, 0.985, "ISAPP working group (2024): a postbiotic specification needs three elements",
        ha="left", va="top", fontsize=8, color=INK)
y1, h1 = 0.66, 0.245
for x, t, sub, status, col, fc, ls in [
        (0.015, "1  Progenitor identity", "genome sequencing", "available", GEN, "#EEF2F7", "-"),
        (0.345, "2  Selected functional\n    components", "which component?\ncan the genome predict it?",
         "missing", PROC, "#FBF1E6", "--"),
        (0.675, "3  Inactivation process", "batch record", "available", GEN, "#EEF2F7", "-")]:
    rbox(x, y1, 0.31, h1, col, fc, ls=ls, lw=1.4 if status == "missing" else 1.0)
    bg.text(x + 0.015, y1 + h1 - 0.03, t, ha="left", va="top", fontsize=8,
            weight="bold", color=col, linespacing=1.1)
    bg.text(x + 0.015, y1 + 0.035, sub, ha="left", va="bottom", fontsize=7, color=INK, linespacing=1.2)
    bg.text(x + 0.295, y1 + 0.035, ("\u2713 " if status == "available" else "? ") + status,
            ha="right", va="bottom", fontsize=7, weight="bold", color=col)
bg.add_patch(FancyArrowPatch((0.50, y1 - 0.01), (0.50, 0.565), arrowstyle="-|>",
                             mutation_scale=10, lw=1.3, color=PROC))
bg.text(0.515, 0.61, "Test case: lipoteichoic acid (LTA)", ha="left", va="center",
        fontsize=8, weight="bold", color=PROC)

bg.text(0.015, 0.515, "The genome sets the capacity; the process sets the value",
        ha="left", va="top", fontsize=8, color=INK, style="italic")
sx, bw, bh = 0.02, 0.165, 0.105
for y, col, fc, src, head, sub in [
        (0.325, GEN,  "#EEF2F7", "Genome",  "capacity", "which enzymes the strain can make"),
        (0.155, PROC, "#FBF1E6", "Process", "value",    "how much D-alanine this lot carries")]:
    rbox(sx, y, bw, bh, col, fc)
    bg.text(sx + bw / 2, y + bh / 2, src, ha="center", va="center",
            fontsize=8, weight="bold", color=col)
    bg.add_patch(FancyArrowPatch((sx + bw + 0.014, y + bh / 2), (sx + bw + 0.070, y + bh / 2),
                                 arrowstyle="-|>", mutation_scale=10, lw=1.3, color=col))
    bg.text(sx + bw + 0.084, y + bh / 2 + 0.024, head, ha="left", va="center",
            fontsize=8, weight="bold", color=col)
    bg.text(sx + bw + 0.084, y + bh / 2 - 0.027, sub, ha="left", va="center", fontsize=7, color=INK)
bg.text(sx, 0.105, "Only the value is lot-specific, and only it can be measured",
        ha="left", va="top", fontsize=7, color=GREY, style="italic")

# ── preview box: the three reporting bands delivered in Figure 4 ──
cx, cy, cw, ch = 0.635, 0.04, 0.35, 0.47
rbox(cx, cy, cw, ch, OUT, "#E8F3F2")
bg.text(cx + 0.016, cy + ch - 0.028, "Fill element 2: state on the\ncertificate of analysis",
        ha="left", va="top", fontsize=8, weight="bold", color=OUT, linespacing=1.15)
for i, (col, band, what) in enumerate([
        (B1, "every lot", "substitution; lipoprotein control"),
        (B2, "batch record", "the process window"),
        (B3, "once per process", "anchor; substituents; chain length")]):
    yy = cy + ch - 0.145 - 0.082 * i
    bg.add_patch(Rectangle((cx + 0.022, yy - 0.030), 0.016, 0.040, color=col, lw=0))
    bg.text(cx + 0.048, yy + 0.002, band, ha="left", va="center",
            fontsize=7.5, weight="bold", color=col)
    bg.text(cx + 0.048, yy - 0.040, what, ha="left", va="center", fontsize=6.8, color=INK)
bg.plot([cx + 0.022, cx + cw - 0.022], [cy + 0.072, cy + 0.072], color=OUT, lw=0.5, alpha=0.6)
bg.text(cx + 0.022, cy + 0.020, "set out in full in Figure 4; a template\nfor other components (EPS, surface proteins)",
        ha="left", va="bottom", fontsize=6.8, color=OUT, style="italic", linespacing=1.25)

# Shows: Figure 1 concept: the three ISAPP elements of a postbiotic specification with the functional component missing; LTA as the test case; a schematic reading genome to capacity and process to value; and a preview box giving the three reporting bands that Figure 4 delivers in full.
# Methods:
# 1. Same layout as the graphical abstract without its title band, for use as Figure 1 of the condensed Opinion.
# 2. The three elements are those proposed by the ISAPP 2024 working group.
# 3. The preview box lists the three reporting bands of Figure 4 in the same three tints, so the opening and closing figures read as a pair; the items within each band are given in Figure 4.
# Changed: the preview box now lists the three reporting bands with Figure 4's tints and points to Figure 4, in place of three single items.
fig.savefig("figure1_concept.png", dpi=400)
check_figure(fig, "figure1_concept.png", final_width_in=6.65, min_pt=6.5)
plt.close(fig)
