"""Single source of truth for report-figure styling.

Locked 2026-12-08 for the final write-up. Independent of the slide deck.
Palette slots come from the validated data-viz default (blue / orange / aqua /
violet); the three-hue series set passes CVD and normal-vision separation on an
all-pairs check against a white surface, and the four logo hues pass on an
adjacent check (letter glyphs carry identity, so colour there is redundant).

Import and call `apply()` before building any figure:

    from figtheme import apply, SERIES, BASE_COLOR, save
    apply()
"""
from __future__ import annotations

import matplotlib
import matplotlib.pyplot as plt

# ---- surface and ink ----------------------------------------------------
SURFACE = "#ffffff"
INK = "#191919"        # titles, values
INK2 = "#666666"       # axis labels, tick labels, captions
GRID = "#ebebeb"       # y-grid only, behind the marks

# ---- series slots -------------------------------------------------------
BLUE = "#257de0"       # slot 1: the model under test (baseline + H-bond), the signal
ORANGE = "#f47230"     # slot 2: the second template / second series
AQUA = "#00b894"       # slot 3: third series, used sparingly
VIOLET = "#6a4ce2"     # slot 4: logos only
NEUTRAL = "#9c9c9c"    # the comparison series: baseline, measured assay, decoys
NEUTRAL_SOFT = "#d8d8d8"  # the flat-motif scale bar, reference rules
FILL_EMPTY = "#f2f2f2"    # "no data here" column fill

# ---- status (fixed by the data-viz reference palette, never themed) -----
# Used only to mark a value that fails a stated threshold; always with a label,
# never as a series colour.
CRITICAL = "#dc3c3d"

SERIES = (BLUE, ORANGE, AQUA)
MODEL_COLOR = {
    "jaspar": INK2,
    "baseline": NEUTRAL,
    "baseline_hbond": BLUE,
    "flat": NEUTRAL_SOFT,
}
TEMPLATE_COLOR = {"5EDN_A": BLUE, "5EF6_A": ORANGE, "5EGO_B": AQUA,
                  "5EDN": BLUE, "5EF6": ORANGE, "5EGO": AQUA}
BASE_COLOR = {"A": AQUA, "C": BLUE, "G": ORANGE, "T": VIOLET}

ROW_LABEL = {
    "jaspar": "JASPAR",
    "baseline": "baseline (stand-in)",
    "baseline_hbond": "baseline + H-bond",
    "flat": "flat motif",
}

DPI = 300  # print


def apply() -> None:
    """Set the rcParams every report figure inherits."""
    matplotlib.use("Agg")
    plt.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "savefig.dpi": DPI,
        "figure.dpi": 120,
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.titlepad": 8,
        "axes.labelsize": 8.5,
        "axes.labelcolor": INK2,
        "axes.edgecolor": INK2,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.7,
        "text.color": INK,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "legend.frameon": False,
        "legend.fontsize": 8,
        "legend.handlelength": 1.3,
        "lines.linewidth": 1.6,
        "lines.markersize": 5,
        "patch.linewidth": 0,
    })


def grid_x_only(ax) -> None:
    """Categorical x axis: keep the y grid, drop the x grid."""
    ax.grid(axis="x", visible=False)
    ax.grid(axis="y", visible=True)


def save(fig, path) -> None:
    fig.savefig(path, dpi=DPI, bbox_inches="tight", facecolor=SURFACE)
    plt.close(fig)
    print(f"wrote {path}")
