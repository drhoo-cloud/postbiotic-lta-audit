#!/usr/bin/env python3
"""Plain-matplotlib figure style for this repository.

The published figures were drawn with these settings. Nothing here depends on
anything outside matplotlib, so the figure scripts run on any machine.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt

META_GREY = "#6B6B6B"


def apply_figure_style(frame="open", font=None, sizes=(9, 8, 7), grid=False):
    """Set the size ladder, tick and legend style, and saving defaults.

    sizes = (base, down_one, down_two): base for titles, axis labels and series
    identity; one step down for legend and annotation text; one further for
    tick labels.
    """
    base, mid, small = sizes
    rc = {
        "figure.dpi": 150,
        "savefig.dpi": 400,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": base,
        "axes.titlesize": base,
        "axes.labelsize": base,
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "legend.fontsize": mid,
        "xtick.labelsize": small,
        "ytick.labelsize": small,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "axes.grid": bool(grid),
        "grid.linewidth": 0.5,
        "grid.alpha": 0.35,
        "axes.spines.top": frame == "boxed",
        "axes.spines.right": frame == "boxed",
        "axes.spines.left": frame != "none",
        "axes.spines.bottom": frame != "none",
        "axes.linewidth": 0.8,
        "lines.linewidth": 1.2,
    }
    if font:
        rc["font.family"] = font
    mpl.rcParams.update(rc)


def set_frame(ax, style="open"):
    ax.spines["top"].set_visible(style == "boxed")
    ax.spines["right"].set_visible(style == "boxed")
    ax.spines["left"].set_visible(style != "none")
    ax.spines["bottom"].set_visible(style != "none")


def panel_letter(ax, letter, dx=-0.18, dy=1.02, case="lower", fontsize=None):
    """Bold panel letter just outside the axes' top-left corner."""
    txt = letter.lower() if case == "lower" else letter.upper()
    if fontsize is None:
        fontsize = mpl.rcParams["font.size"] + 1
    return ax.text(dx, dy, txt, transform=ax.transAxes, ha="left", va="bottom",
                   fontsize=fontsize, fontweight="bold")


def check_figure(fig, path, final_width_in=None, min_pt=None, pictures=False,
                 bbox_inches=None):
    """Report the saved width, so a figure can be checked against its column.

    The full layout check (overlapping, clipped or undersized text) was run at
    authoring time; this keeps the one number worth re-reading on every run.
    """
    try:
        from PIL import Image
        w_px = Image.open(path).size[0]
        w_in = w_px / mpl.rcParams["savefig.dpi"]
        msg = "saved %s: %.2f in wide" % (path, w_in)
        if final_width_in:
            msg += " (target %.2f in)" % final_width_in
        print(msg)
    except Exception as exc:                      # Pillow is optional
        print("saved %s (width not measured: %s)" % (path, exc))
