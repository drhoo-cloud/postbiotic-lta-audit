#!/usr/bin/env python3
"""Figure S5, final version.

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
GREY = "#6B6B6B"
d5 = json.load(open(REPO / "data/figS5_data.json"))
for r in d5["recs"]:
    r["strain"] = r["strain"].replace("(n-butanol extract)", "(BuOH)").replace("subsp. ", "")
recs = sorted(d5["recs"], key=lambda r: (-sum(r["has"]), r["strain"]))
HEAD = ["Anchor", "D-alanine", "Glycosyl\nsubstituent", "Chain\nlength", "Acyl\nchains"]
fig, ax = plt.subplots(figsize=(6.65, 4.7))
fig.subplots_adjust(left=0.415, right=0.965, top=0.875, bottom=0.05)
m = len(recs)
for i, r in enumerate(recs):
    for j, got in enumerate(r["has"]):
        ax.add_patch(Rectangle((j - 0.4, i - 0.38), 0.8, 0.76,
                               facecolor="#2F4B7C" if got else "white",
                               edgecolor="#2F4B7C" if got else "#C9CDD2", lw=0.6))
    k = sum(r["has"])
    ax.text(5.2, i, f"{k}/5", va="center", ha="left", fontsize=6.6,
            color="#2F4B7C" if k == 5 else GREY, weight="bold" if k == 5 else "normal")
ax.set_xlim(-0.6, 6.0); ax.set_ylim(m - 0.4, -1.75)
ax.set_xticks(range(5))
ax.set_xticklabels(HEAD, fontsize=7, linespacing=1.2)
ax.xaxis.set_ticks_position("top")
ax.set_yticks(range(m))
ax.set_yticklabels([r["strain"] for r in recs], fontsize=6.6, fontstyle="italic")
for s in ("top", "right", "left", "bottom"): ax.spines[s].set_visible(False)
ax.tick_params(length=0)
full = sum(1 for r in recs if sum(r["has"]) == 5)
ax.text(-0.6, m - 0.15, f"filled = reported for that strain   \u00b7   "
                        f"{full} of {m} records report all five layers",
        fontsize=6.8, color=GREY, va="top")
# Shows: Figure S5: presence grid of the five structural layers for each lactic acid bacterial record with characterized lipoteichoic acid, layers across and strains down. Only 5 of 29 records report all five layers; chain length is reported for 7, against 27 for the anchor and 24 each for D-alanine and acyl chains.
# Methods:
# 1. Rows are the lactic acid bacterial records in the structure map with any characterized lipoteichoic acid; the four control-organism strains are excluded, and one strain extracted two ways contributes two records.
# 2. A cell is filled where that record carries a value for that layer, and left open where it is blank or marked not reported.
# 3. Records are ordered by how many layers they report, then by name; the fraction at the right is that record's count.
fig.savefig("FigureS5_strain_record.png", dpi=400, bbox_inches=None)
check_figure(fig, "FigureS5_strain_record.png", final_width_in=6.65, min_pt=6.5, bbox_inches=None)
plt.close(fig)
