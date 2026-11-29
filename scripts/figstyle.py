"""Shared visual style for Agescape main figures 1-4.

One consistent visual system (Okabe-Ito colorblind-safe palette):
  BLUE      #0072B2  falls / negative direction
  VERMILION #D55E00  rises / positive direction
  GREEN     #009E73  passes / confirms
  GREY      #7F7F7F  null / not significant
  GOLD      #E69F00  reference and chance lines only
  INK       #333333  text and axes
  GRID      #E5E5E5  light gridlines

Rules: same fonts everywhere, despined axes, zero line in dark grey,
95 percent intervals on every slope, units on every axis, no clutter.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

BLUE = "#0072B2"
VERMILION = "#D55E00"
GREEN = "#009E73"
GREY = "#7F7F7F"
GOLD = "#E69F00"
INK = "#333333"
GRID = "#E5E5E5"
LIGHT_BLUE = "#56B4E9"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def style_ax(ax, xgrid=True):
    """Despine, light x grid, dark zero line if it is in range."""
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    if xgrid:
        ax.xaxis.grid(True, color=GRID, linewidth=0.7, linestyle="-")
        ax.set_axisbelow(True)
    ax.tick_params(length=3, color=INK)


def zero_line(ax, color=INK, lw=0.9):
    ax.axvline(0, color=color, linewidth=lw, linestyle="-", zorder=1)


def dir_color(effect, significant=True):
    """Colour by direction; grey when not significant."""
    if not significant:
        return GREY
    return VERMILION if effect > 0 else BLUE


def forest(ax, labels, effects, los, his, colors, qlabels=None,
           xlim=None, xlabel="", marker="o", ms=6, elinewidth=1.4,
           labelsize=9, qsize=8, opens=None, qlabel_x=None):
    """Horizontal forest plot. Rows listed top to bottom as given.
    `opens`: optional list of bool; an open (unfilled) marker marks a
    non-significant row. `qlabel_x`: x (data coords) for the q/p labels;
    default is the right xlim edge. For narrow panels, pass a qlabel_x
    just right of the longest error bar so the labels do not spill into
    the neighbouring panel. Returns the y positions used."""
    n = len(labels)
    y = np.arange(n - 1, -1, -1, dtype=float)
    opens = opens or [False] * n
    for yi, eff, lo, hi, c, op in zip(y, effects, los, his, colors, opens):
        ax.plot([lo, hi], [yi, yi], color=c, linewidth=elinewidth,
                solid_capstyle="round", zorder=2)
        ax.plot([eff], [yi], marker=marker, markersize=ms, color=c,
                markerfacecolor="white" if op else c,
                markeredgecolor=c, markeredgewidth=0.9 if op else 0.7,
                zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=labelsize)
    if xlim is not None:
        ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)
    zero_line(ax)
    if qlabels is not None:
        xq = qlabel_x if qlabel_x is not None else ax.get_xlim()[1]
        for yi, q in zip(y, qlabels):
            ax.text(xq, yi, q, va="center", ha="left", fontsize=qsize,
                    color=INK)
    return y


def save_fig(fig, outdir, stem):
    """Save PDF (vector, for the tex) and PNG at 200 dpi (for the Doc)."""
    pdf = outdir / (stem + ".pdf")
    png = outdir / (stem + ".png")
    fig.savefig(pdf, format="pdf", bbox_inches="tight")
    fig.savefig(png, format="png", dpi=200, bbox_inches="tight")
    return pdf, png


def legend_handles():
    return [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=VERMILION,
               markersize=7, label="Rises with age"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=BLUE,
               markersize=7, label="Falls with age"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white",
               markeredgecolor=GREY, markersize=7,
               label="Not significant"),
    ]
