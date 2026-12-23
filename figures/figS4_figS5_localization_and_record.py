#!/usr/bin/env python3
"""Figures S4 and S5 (S5 is then redrawn by figS5_strain_record.py).

Run from anywhere; paths resolve against the repository root.
This is the code that produced the published PNG.
"""
import os, json, pathlib
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))
from figstyle import apply_figure_style, panel_letter, check_figure
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
apply_figure_style(sizes=(9, 8, 7))
REPO = pathlib.Path(__file__).resolve().parent.parent
GREY = "#6B6B6B"

fg = sorted([d for d in json.load(open(REPO / "data/figdata.json")) if not d["ctrl"]],
            key=lambda d: -d["n"])
CLS = [("A", "membrane-anchored", "#2F4B7C"), ("B", "secreted", "#5B7FB4"),
       ("C", "cytoplasmic", "#9AA3AD"), ("Dd", "DltE absent", "#C0392B"),
       ("E", "dlt operon absent", "#7B2D26")]
fig, ax = plt.subplots(figsize=(6.65, 5.3))
fig.subplots_adjust(left=0.295, right=0.915, top=0.905, bottom=0.075)
n = len(fg)
for i, d in enumerate(fg):
    left = 0.0
    for key, _, col in CLS:
        w = 100.0 * d[key] / d["n"]
        if w > 0: ax.barh(i, w, left=left, height=0.68, color=col, zorder=2)
        left += w
    ax.text(102, i, f"{d['n']:,}", va="center", ha="left", fontsize=6.6, color=GREY)
ax.set_yticks(range(n)); ax.set_yticklabels([d["sp"] for d in fg], fontsize=7, fontstyle="italic")
ax.invert_yaxis(); ax.set_ylim(n - 0.5, -1.4)
ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("Genomes of that species (%)", fontsize=8)
ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
ax.text(102, -1.15, "genomes", fontsize=6.6, color=GREY, va="center", ha="left")
ax.legend(handles=[Patch(color=c, label=f"{k[0]} {lab}") for k, lab, c in CLS],
          ncol=5, loc="lower left", bbox_to_anchor=(0.0, 1.005), frameon=False,
          fontsize=6.8, handlelength=1.0, handleheight=0.8, columnspacing=1.0, handletextpad=0.4)
# Shows: Figure S4: stacked bars of predicted DltE localization in each of the 31 screened species, percentage of that species' genomes across, species down by genome count. Classes run from membrane-anchored and secreted, which allow extracytoplasmic removal, to cytoplasmic, DltE absent and dlt operon absent, which do not; most species fall almost entirely into one class.
# Methods:
# 1. Each genome of the census screen was assigned one class: DltE membrane-anchored, secreted or cytoplasmic by topology prediction, DltE absent, or the whole dlt operon absent.
# 2. Bars give the percentage of that species' genomes in each class; the number at the right is the genomes screened for that species.
# 3. Species are ordered by genomes screened, largest first.
fig.savefig("FigureS4_localization.png", dpi=400, bbox_inches=None)
check_figure(fig, "FigureS4_localization.png", final_width_in=6.65, min_pt=6.5, bbox_inches=None)
plt.close(fig)

d5 = json.load(open(REPO / "data/figS5_data.json"))
for r in d5["recs"]:
    r["strain"] = r["strain"].replace("(n-butanol extract)", "(BuOH)").replace("subsp. ", "")
recs = sorted(d5["recs"], key=lambda r: (-sum(r["has"]), r["strain"]))
L = d5["layers"]
fig, ax = plt.subplots(figsize=(6.65, 4.6))
fig.subplots_adjust(left=0.415, right=0.965, top=0.885, bottom=0.055)
m = len(recs)
for i, r in enumerate(recs):
    for j, got in enumerate(r["has"]):
        ax.add_patch(Rectangle((j - 0.4, i - 0.38), 0.8, 0.76,
                               facecolor="#2F4B7C" if got else "white",
                               edgecolor="#2F4B7C" if got else "#C9CDD2", lw=0.6))
    k = sum(r["has"])
    ax.text(5.2, i, f"{k}/5", va="center", ha="left", fontsize=6.6,
            color="#2F4B7C" if k == 5 else GREY, weight="bold" if k == 5 else "normal")
ax.set_xlim(-0.6, 6.0); ax.set_ylim(m - 0.4, -1.45)
ax.set_xticks(range(5)); ax.set_xticklabels(L, fontsize=7)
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
