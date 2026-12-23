#!/usr/bin/env python3
"""Figure S3.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import numpy as np
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
NAVY, RED, GREY, INK = "#2F4B7C", "#C0392B", "#6B6B6B", "#222222"
PURPLE = "#7B5EA7"

# ───────── Figure S3: MprF long and short forms ─────────
m = json.load(open(REPO / "data/figS3_data.json"))
m.sort(key=lambda d: (-round(d["long"]), -round(d["short"]), d["sp"]))
fig, ax = plt.subplots(figsize=(6.65, 2.5))
n = len(m)
for i, d in enumerate(m):
    for row, key, col in ((0, "long", PURPLE), (1, "short", RED)):
        f = d[key]
        ax.add_patch(Rectangle((i - 0.38, row - 0.34), 0.76, 0.68,
                               facecolor=col if f >= 0.5 else "white",
                               edgecolor=col if f >= 0.5 else "#C9CDD2",
                               lw=0.6, alpha=1.0 if f >= 0.5 else 1.0))
ax.set_xlim(-0.7, n - 0.3); ax.set_ylim(1.75, -0.95)
ax.set_yticks([0, 1]); ax.set_yticklabels(["MprF, long form\n(catalytic + flippase)",
                                           "MprF, short form\n(flippase only)"], fontsize=7, linespacing=1.25)
ax.set_xticks(range(n))
ax.set_xticklabels([d["sp"] for d in m], fontsize=6.5, rotation=52, ha="right", fontstyle="italic")
for s in ("top", "right", "left", "bottom"): ax.spines[s].set_visible(False)
ax.tick_params(length=0)
nl = sum(1 for d in m if d["long"] >= 0.5); ns = sum(1 for d in m if d["short"] >= 0.5)
ax.text(0, -0.85, f"filled = present in at least half the genomes of that species   \u00b7   "
                  f"long form in {nl} of {n} species, short form in {ns} of {n}",
        fontsize=6.8, color=GREY, va="bottom")
# Shows: Figure S3: presence grid of the two MprF forms across the 31 screened species, long form on the upper row and short form on the lower. The long form is present in 17 species and the short form in 28, so most species carry the flippase-only form and about half also carry the catalytic one.
# Methods:
# 1. Each genome of the census screen was scored for a long MprF (catalytic plus flippase domains) and a short MprF (flippase only) by the screen's own profile criteria.
# 2. A square is filled where the form is present in at least half the genomes of that species, and left open otherwise.
# 3. Species are ordered by presence of the long form, then the short form, then name.
fig.savefig("FigureS3_mprf.png", dpi=400)
check_figure(fig, "FigureS3_mprf.png", final_width_in=6.65, min_pt=6.5)
plt.close(fig)
print("S3 done")
