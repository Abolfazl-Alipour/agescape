"""Figure 5: interneuron replication, redrawn in the serif journal style.

REBUILT (Nov 29, 2026) from the same source as figures-v2/fig4-interneuron.pdf
(scripts/build_optimization_figures.py::fig4_interneuron): the design, data,
axes, and annotations are unchanged; only the typography and spacing changed
(STIX serif, larger type, more whitespace). It is no longer a byte copy.

Source: results/followup-mature-interneuron-genes.csv: per-gene mature-to-old
age slopes in Mount Sinai brain samples (MSSM) and Human Brain Collection
Core (HBCC) for four interneuron types. Rings mark genes passing false
discovery rate correction in both cohorts in the same direction. TRMT11 is
the only gene significant in all three types in both cohorts.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
sys.path.insert(0, str(REPO / "scripts"))
from figstyle import INK, style_ax, save_fig

TEAL = "#147d82"
BLUE_DOTS = "#4478a6"
GREY_DOTS = "#a0a0a0"
ZERO_GREY = "#dddddd"


def main():
    genes = pd.read_csv(REPO / "results" /
                        "followup-mature-interneuron-genes.csv")
    rep = pd.read_csv(REPO / "results" /
                      "followup-mature-interneuron-replication.csv")
    rep = rep.set_index("short_type")
    # Genome-wide MSSM-to-HBCC correlations (tex Results L410). No
    # interval for these correlations exists in the source report
    # (reports/followup-mature-interneuron.md) or in the replication
    # CSV: the report's only 95 percent CI table is for the SEA-AD
    # correlations, which are different numbers, so the panels print
    # r and gene count with no interval.
    STATS = {
        "VIP": {"r": 0.7523, "n": 1862, "both_fdr": 4},
        "pvalb": {"r": 0.6299, "n": 1797, "both_fdr": 8},
        "sst": {"r": 0.6996, "n": 1826, "both_fdr": 41},
        "GABA": {"r": 0.4085, "n": 1792, "both_fdr": 0},
    }
    for short, s in STATS.items():
        row = rep.loc[short]
        assert abs(float(row["gw_pearson_r"]) - s["r"]) < 5e-5, (short, row)
        assert int(row["n_tested_both"]) == s["n"], (short, row)
        assert int(row["both_fdr_same_direction"]) == s["both_fdr"], \
            (short, row)
    tr = genes[genes["gene"] == "TRMT11"]
    assert set(tr["short_type"]) == {"VIP", "pvalb", "sst"}
    assert (tr["tier"] == "both_FDR").all()
    # Ring counts: same-direction genes passing FDR correction in both cohorts.
    both_counts = genes[genes["tier"] == "both_FDR"].groupby("short_type").size().to_dict()
    assert both_counts.get("VIP", 0) == 4, both_counts
    assert both_counts.get("pvalb", 0) == 8, both_counts
    assert both_counts.get("sst", 0) == 41, both_counts
    assert both_counts.get("GABA", 0) == 0, both_counts
    # TRMT11 slopes: 0.00205 to 0.00406 log counts per 10,000 per year.
    assert abs(tr["slope_mssm"].min() - 0.00205) < 1e-4, tr["slope_mssm"].min()
    assert abs(tr["slope_hbcc"].max() - 0.00406) < 1e-4, tr["slope_hbcc"].max()
    # ONE common axis scale across all four panels: the largest absolute
    # slope in any panel is 0.01186 (SST), so 0.012 covers every panel.
    assert genes[["slope_mssm", "slope_hbcc"]].abs().max().max() < 0.012
    lim = 0.012
    titles = {"VIP": "VIP interneurons", "pvalb": "PVALB interneurons",
              "sst": "SST interneurons", "GABA": "Broad GABAergic neurons"}

    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.6))
    for ax, short in zip(axes.ravel(), ("VIP", "pvalb", "sst", "GABA")):
        part = genes[genes["short_type"] == short]
        both = part["tier"] == "both_FDR"
        base_color = GREY_DOTS if short == "GABA" else BLUE_DOTS
        ax.scatter(part.loc[~both, "slope_mssm"], part.loc[~both, "slope_hbcc"],
                   s=18, color=base_color, alpha=0.55, linewidths=0)
        ax.scatter(part.loc[both, "slope_mssm"], part.loc[both, "slope_hbcc"],
                   s=34, facecolors="none", edgecolors=TEAL, linewidths=1.4)
        ax.axhline(0, color=ZERO_GREY, lw=1.2)
        ax.axvline(0, color=ZERO_GREY, lw=1.2)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xticks([-lim, -lim / 2, 0, lim / 2, lim])
        ax.set_xticklabels([f"{t:.3f}" for t in [-lim, -lim / 2, 0, lim / 2, lim]])
        ax.set_yticks([-lim, -lim / 2, 0, lim / 2, lim])
        ax.set_yticklabels([f"{t:.3f}" for t in [-lim, -lim / 2, 0, lim / 2, lim]])
        ax.set_title(titles[short], fontsize=13.5, pad=8)
        ax.set_xlabel("Mount Sinai brain samples (MSSM) age slope", fontsize=12)
        ax.set_ylabel("Human Brain Collection Core (HBCC) age slope", fontsize=12)
        style_ax(ax, xgrid=False)
        # Genome-wide correlation, gene count, and both-cohort FDR
        # count, printed on the panel (no interval exists in sources).
        s = STATS[short]
        ax.text(0.04, 0.96,
                f"r = {s['r']:.4f}\nn = {s['n']:,} genes\n"
                f"{s['both_fdr']} pass FDR in both cohorts",
                transform=ax.transAxes, ha="left", va="top", fontsize=11,
                color=INK, bbox=dict(facecolor="white", alpha=0.85,
                                     edgecolor="none", pad=3))
        t = tr[tr["short_type"] == short]
        if len(t):
            row = t.iloc[0]
            # SST label goes down-right of the point: the ring cluster sits
            # up-right of TRMT11 there, and the down-right area is clear.
            xytext = (14, -26) if short == "sst" else (12, 10)
            ax.annotate("TRMT11", (row["slope_mssm"], row["slope_hbcc"]),
                        textcoords="offset points", xytext=xytext, fontsize=12,
                        fontweight="bold", color=TEAL,
                        arrowprops=dict(arrowstyle="-", color=TEAL, lw=1.2))
    fig.suptitle("Genes passing false discovery rate correction in Mount Sinai brain samples (MSSM);\n"
                 "rings mark same-direction replication in Human Brain Collection Core (HBCC)",
                 fontsize=14, fontweight="bold", y=0.995)
    fig.tight_layout()
    fig.subplots_adjust(top=0.88, hspace=0.45, wspace=0.30)
    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig5-interneuron")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")
    print("ring counts: VIP 4, PVALB 8, SST 41, GABA 0 (asserted)")


if __name__ == "__main__":
    main()
