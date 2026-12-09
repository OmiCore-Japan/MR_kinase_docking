"""Shared figure style for the manuscript figures.

One place for the palette, fonts, panel labelling and saving, so that every
figure in the paper reads as one system and a change to the look is a one-line
change rather than an edit to nine scripts.

Colour choices are computed, not eyeballed. The categorical slots below are the
dataviz reference palette in its documented order, and they were run through
that skill's validator before use:

  series palette (4 slots, bars/legends/adjacent marks)
    #257de0 blue, #f47230 orange, #00b894 aqua, #f2a600 yellow
    -> ALL CHECKS PASS on the adjacent pairlist, light mode
       (worst adjacent CVD dE 11.8 protan, normal-vision dE 23.8)
    -> three of the four sit below 3:1 contrast on white, so the "relief rule"
       applies: every panel using them carries direct labels or a legend AND a
       data table in the supplement. That is why the series name is written next
       to the mark in these figures rather than relying on the colour.

  NO four-hue set passes the ALL-PAIRS check used for scatter and bubble marks
  (checked: blue/orange/aqua + violet, + red, and yellow variants; the best
  failing pair is dE 12.4 against a floor of 15). So scatter panels never put
  four series in one axes: they either facet by series (small multiples) or
  reduce to MR-vs-rest in blue against grey, which is also the comparison the
  paper is making.

  z is a signed deviation with a meaningful zero (0 = indistinguishable from
  background), so heatmaps use a DIVERGING ramp with a neutral grey midpoint,
  warm = stronger engagement. Never a rainbow: a rainbow ramp invents visual
  boundaries at arbitrary values and is unreadable in greyscale print.
"""
from __future__ import annotations

import os

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

# ---- palette ---------------------------------------------------------------
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
MAGENTA, GREEN, VIOLET, RED = "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"
SERIES = {"MR": BLUE, "TB": ORANGE, "AA": AQUA, "AW": YELLOW}
INK, INK2, INK3 = "#191919", "#666666", "#9c9c9c"
GRID = "#e4e4e4"
SURFACE = "#ffffff"
MUTED = "#c8c8c8"          # the "everything else" grey in MR-vs-rest panels

# kinase groups: 9 categories, which is past any validated categorical set.
# They are therefore encoded as an ORDINAL ramp of one hue plus a text label on
# every band, never as nine competing hues.
GROUP_ORDER = ["TK", "TKL", "STE", "CK1", "AGC", "CAMK", "CMGC", "Other",
               "Atypical"]
GROUP_RAMP = ["#0e3d7e", "#1757ac", "#2370cd", "#338ced", "#519ced",
              "#6aabf1", "#84b9f3", "#9dc8f7", "#cce3fd"]
GROUP_COLOR = dict(zip(GROUP_ORDER, GROUP_RAMP))

# sequential (magnitude, one hue, light -> dark)
SEQ = LinearSegmentedColormap.from_list(
    "seq_blue", ["#eef5fd", "#cce3fd", "#9dc8f7", "#519ced", "#2370cd",
                 "#0f4a96", "#0e3d7e"])
# diverging (signed, grey midpoint, warm = better)
DIV = LinearSegmentedColormap.from_list(
    "div_bluered", ["#0e3d7e", "#2370cd", "#84b9f3", "#efefef",
                    "#f8a9a9", "#ec4647", "#a51f20"])


def z_norm(vmin=-3.0, vcenter=0.0, vmax=4.0):
    """Diverging norm pinned at z = 0, so grey always means 'same as
    background' in every panel of every figure."""
    return TwoSlopeNorm(vmin=vmin, vcenter=vcenter, vmax=vmax)


def use_style() -> None:
    mpl.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 600,                 # journal print requirement
        "savefig.bbox": "tight",
        "savefig.facecolor": SURFACE,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 7,                     # single-column journal figure
        "axes.labelsize": 7.5,
        "axes.titlesize": 8,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.labelcolor": INK,
        "axes.edgecolor": INK2,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "legend.fontsize": 6.5,
        "legend.frameon": False,
        "lines.linewidth": 1.2,
        "lines.markersize": 3.5,
        "patch.linewidth": 0.4,
        "text.color": INK,
        "pdf.fonttype": 42,                 # editable text in the PDF
        "ps.fonttype": 42,
    })


def panel(ax, letter: str, dx: float = -0.085, dy: float = 1.045) -> None:
    """Journal-style bold panel letter, outside the axes."""
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="top", ha="left", color=INK)


def despine(ax, left=False, bottom=False) -> None:
    for side, off in (("left", left), ("bottom", bottom)):
        ax.spines[side].set_visible(not off)


def save(fig, outdir: str, name: str, formats=("png", "pdf")) -> list[str]:
    os.makedirs(outdir, exist_ok=True)
    paths = []
    for ext in formats:
        p = f"{outdir}/{name}.{ext}"
        fig.savefig(p)
        paths.append(p)
    plt.close(fig)
    return paths


def caption(fig, text: str, y: float = -0.02) -> None:
    """Figure caption drawn into the image itself, so a figure that travels
    without its manuscript still says what it shows."""
    fig.text(0.008, y, text, ha="left", va="top", fontsize=6,
             color=INK2, wrap=True)
