"""Figure 3: agreement breaks as the comparison widens (Levels 0-3).

Sources (all read from the repo):
  results/followup-mature-hierarchy-level0.csv
    - per-unit significant-gene counts; the script aggregates per species
      and asserts the top-unit concentration shares from the tex
  results/followup-mature-concordance-figure-data.csv
    - mouse within-tissue and cross-tissue, human within-cohort
      (observed correlation, null mean, p)
  results/followup-mature-hierarchy-level2.csv
    - human cross-cohort and fly head-vs-body (observed, null mean, p)
  reports/followup-mature-concordance-hierarchy.md, lines 111-113, 186-191
    - fly and worm Level 1 (not in the CSVs) and all Level 3 numbers;
      hard-coded here with that citation, asserted against the tex
  report/plos-one/final-plos-one.tex, hierarchy subsection (lines 354-368)

A unit is one cell type in one tissue or cohort, one separate test.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
sys.path.insert(0, str(REPO / "scripts"))
from figstyle import (BLUE, VERMILION, GREEN, GREY, GOLD, INK, style_ax,
                      save_fig)

# Species colours, used consistently across panels A-C.
SPECIES_COLOR = {
    "Mouse": BLUE,
    "Human": GOLD,
    "Fly": GREEN,
    "Worm": VERMILION,
}
# Level 1 fly, from the hierarchy report (cited in load_levels12).
# Worm Level 1 is read from the level2 CSV (single stratum).
L1_EXTRA = {
    "Fly": (0.2191, 0.0381, 0.0010, 99, 72),
}
L3 = {
    "gene_agree": 0.391, "gene_chance": 0.5, "n_pairs": 28,
    "func_agree": 0.197, "func_expected": 0.386, "n_funcs": 1423,
    "n_agree": 0, "n_disagree": 1, "n_unclear": 1422, "n_agree_rows": 280,
}


def load_level0():
    d = pd.read_csv(REPO / "results" / "followup-mature-hierarchy-level0.csv")
    out = {}
    for sp in ("Mouse", "Human", "Fruit fly", "C. elegans"):
        sub = d[d["species"] == sp]
        n_units = len(sub)
        n_sig = int((sub["n_significant_q05"] > 0).sum())
        total = int(sub["n_significant_q05"].sum())
        top3 = sub.nlargest(3, "n_significant_q05")
        top3_share = top3["n_significant_q05"].sum() / total if total else 0.0
        out[sp] = {"n_units": n_units, "n_sig": n_sig, "total": total,
                   "top3_share": top3_share,
                   "top3": list(zip(top3["tissue_cohort"],
                                    top3["cell_type"],
                                    top3["n_significant_q05"]))}
    # Assert against the tex values.
    assert out["Mouse"]["n_sig"] == 13 and out["Mouse"]["n_units"] == 59
    assert out["Mouse"]["total"] == 2884
    assert abs(out["Mouse"]["top3_share"] - 0.960) < 0.005, out["Mouse"]
    assert out["Human"]["n_sig"] == 35 and out["Human"]["n_units"] == 127
    assert out["Human"]["total"] == 8771
    assert abs(out["Human"]["top3_share"] - 0.497) < 0.005, out["Human"]
    assert out["Fruit fly"]["n_sig"] == 87 and out["Fruit fly"]["n_units"] == 99
    assert out["Fruit fly"]["total"] == 30418
    assert out["C. elegans"]["n_sig"] == 5 and out["C. elegans"]["n_units"] == 10
    assert out["C. elegans"]["total"] == 2868
    # Worm: embryonic (2,358) + germline (463) = 98.4 percent. The CSV
    # carries the atlas labels verbatim, including the typo
    # 'Embroynic_cells'; the figure uses plain English.
    w = d[d["species"] == "C. elegans"]
    eg = w[w["cell_type"].isin(["Embroynic_cells", "Germline"])]
    assert len(eg) == 2, eg
    assert eg["n_significant_q05"].sum() == 2358 + 463, eg
    assert abs(eg["n_significant_q05"].sum() / 2868 - 0.984) < 0.005
    return out


def load_levels12():
    cd = pd.read_csv(REPO / "results" /
                     "followup-mature-concordance-figure-data.csv")
    l2 = pd.read_csv(REPO / "results" /
                     "followup-mature-hierarchy-level2.csv")
    l1 = {}
    for _, r in cd.iterrows():
        scope = str(r["species_scope"])
        if scope == "Mouse, within tissue":
            l1["Mouse"] = (float(r["observed"]), float(r["null_mean"]),
                           float(r["p_value"]))
        elif scope == "Human, within cohort":
            l1["Human"] = (float(r["observed"]), float(r["null_mean"]),
                           float(r["p_value"]))
    lvl2 = {}
    for _, r in l2.iterrows():
        if r["species"] == "Mouse" and r["scope"] == "cross_tissue":
            lvl2["Mouse"] = (float(r["observed_mean_pearson"]),
                             float(r["joint_null_mean"]),
                             float(r["joint_p_greater"]),
                             int(r["n_pairs"]))
        if r["species"] == "Human" and r["scope"] == "cross_cohort":
            lvl2["Human"] = (float(r["observed_mean_pearson"]),
                             float(r["joint_null_mean"]),
                             float(r["joint_p_greater"]),
                             int(r["n_pairs"]))
        if r["species"] == "Fruit fly" and r["scope"] == "cross_stratum_head_body":
            lvl2["Fly"] = (float(r["observed_mean_pearson"]),
                           float(r["joint_null_mean"]),
                           float(r["joint_p_greater"]),
                           int(r["n_pairs"]))
        if r["species"] == "C. elegans" and r["scope"] == "single_stratum_level1_is_level2":
            # Worm has a single stratum, so Level 1 is Level 2.
            l1["Worm"] = (float(r["observed_mean_pearson"]),
                          float(r["joint_null_mean"]),
                          float(r["joint_p_greater"]))
    # Fly Level 1 is not in either CSV; it is in the hierarchy report
    # (reports/followup-mature-concordance-hierarchy.md, line 111).
    obs, null, p, n_units, n_pools = L1_EXTRA["Fly"]
    l1["Fly"] = (obs, null, p)
    # Assert the CSV rows against the tex.
    assert abs(l1["Mouse"][0] - 0.2105) < 1e-4 and abs(l1["Mouse"][2] - 0.0220) < 1e-3
    assert abs(l1["Human"][0] - 0.1793) < 1e-4 and abs(l1["Human"][2] - 0.8152) < 1e-3
    assert abs(l1["Worm"][0] - 0.3621) < 1e-4 and abs(l1["Worm"][2] - 0.0120) < 1e-3
    assert abs(lvl2["Mouse"][0] - 0.0604) < 1e-4 and abs(lvl2["Mouse"][2] - 0.1029) < 1e-3
    assert abs(lvl2["Human"][0] - 0.0139) < 1e-4 and abs(lvl2["Human"][2] - 0.0729) < 1e-3
    assert abs(lvl2["Fly"][0] - 0.0867) < 1e-4 and abs(lvl2["Fly"][2] - 0.0020) < 1e-3
    return l1, lvl2


def obs_null_panel(ax, data, order, title, xmax, qlabel_x=None,
                   title_size=13):
    """Observed (filled, species colour) vs null mean (open grey circle).
    No per-panel legend: one figure-level legend sits at the bottom.
    `qlabel_x` places the p/verdict labels just right of the longest
    data point instead of at the panel edge, so they do not spill into
    the neighbouring panel."""
    y = np.arange(len(order) - 1, -1, -1, dtype=float)
    for yi, sp in zip(y, order):
        obs, null, p = data[sp][:3]
        c = SPECIES_COLOR[sp]
        ax.plot([null, obs], [yi, yi], color=GREY, linewidth=1.2, zorder=1)
        ax.plot([null], [yi], marker="o", markersize=6, color=GREY,
                markerfacecolor="white", markeredgewidth=1.2, zorder=2)
        ax.plot([obs], [yi], marker="o", markersize=7, color=c,
                markeredgecolor="white", markeredgewidth=0.7, zorder=3)
        verdict = "agreement" if p < 0.05 else "null"
        vc = GREEN if p < 0.05 else GREY
        xq = qlabel_x if qlabel_x is not None else xmax
        ax.text(xq, yi, f"p {p:.3g} ({verdict})", va="center", ha="left",
                fontsize=9.5, color=vc, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=10.5)
    ax.set_xlim(0, xmax)
    ax.set_xlabel("Mean correlation of per-gene age slopes")
    ax.set_title(title, loc="left", fontsize=title_size)
    style_ax(ax)


def main():
    l0 = load_level0()
    l1, l2 = load_levels12()

    fig = plt.figure(figsize=(7.2, 8.5))
    gs = GridSpec(2, 2, hspace=0.85, wspace=0.55, figure=fig)
    fig.subplots_adjust(bottom=0.16)
    fig.suptitle("Agreement breaks as the comparison widens",
                 fontsize=14, fontweight="bold", y=0.995)

    # --- A: Level 0, share of units with at least one significant gene --
    # The count text goes inside wide bars (white) and outside narrow
    # ones, so nothing is clipped. The top-unit concentration detail
    # (mouse 96% in 3 limb-muscle units, and so on) is in the caption.
    axA = fig.add_subplot(gs[0, 0])
    order0 = ["Mouse", "Human", "Fly", "Worm"]
    key = {"Mouse": "Mouse", "Human": "Human", "Fly": "Fruit fly",
           "Worm": "C. elegans"}
    shares = [100.0 * l0[key[sp]]["n_sig"] / l0[key[sp]]["n_units"]
              for sp in order0]
    y = np.arange(len(order0) - 1, -1, -1, dtype=float)
    for yi, sp, s in zip(y, order0, shares):
        axA.barh(yi, s, height=0.55, color=SPECIES_COLOR[sp], zorder=2)
        d = l0[key[sp]]
        txt = f"{d['n_sig']} of {d['n_units']} units, {d['total']:,} genes"
        if s >= 70:
            axA.text(s / 2, yi, txt, va="center", ha="center",
                     fontsize=9.5, color="white", fontweight="bold")
        else:
            axA.text(s + 1.5, yi, txt, va="center", fontsize=9.5)
    axA.set_yticks(y)
    axA.set_yticklabels(order0, fontsize=10.5)
    axA.set_xlim(0, 100)
    axA.set_xlabel("Units with at least one significant gene (%)")
    axA.set_title("A  Level 0: signal in single types", loc="left", fontsize=13)
    style_ax(axA, xgrid=False)
    axA.xaxis.grid(True, color="#E5E5E5", linewidth=0.7)

    # --- B: Level 1, within one tissue/cohort ----------------------------
    axB = fig.add_subplot(gs[0, 1])
    obs_null_panel(axB, l1, ["Mouse", "Human", "Fly", "Worm"],
                   "B  Level 1: within-tissue agreement", xmax=0.62,
                   qlabel_x=0.40)

    # --- C: Level 2, across tissues/cohorts of one species ---------------
    # The worm single-stratum note is in the caption, not in the figure.
    # The p labels sit just right of the longest data point (0.10), not
    # at the panel edge, so they do not spill into panel D.
    axC = fig.add_subplot(gs[1, 0])
    obs_null_panel(axC, l2, ["Mouse", "Human", "Fly"],
                   "C  Level 2: across tissues", xmax=0.22,
                   qlabel_x=0.10)

    # --- D: Level 3, across species: below chance ------------------------
    # The gold dashed line is the chance level; it is named in the panel
    # title, not with a floating text that collides with the title.
    gsD = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 1], wspace=0.8)
    axD1 = fig.add_subplot(gsD[0, 0])
    axD1.barh(0, L3["gene_agree"], height=0.5, color=VERMILION, zorder=2)
    axD1.axvline(L3["gene_chance"], color=GOLD, linewidth=1.4,
                 linestyle="--", zorder=3)
    axD1.text(L3["gene_agree"] / 2, 0, "0.391", fontsize=10, ha="center",
              va="center", color="white", fontweight="bold")
    axD1.set_yticks([])
    axD1.set_xlim(0, 0.62)
    axD1.set_xlabel("Sign agreement\n(28 matched pairs)")
    axD1.set_title("Genes", loc="left", fontsize=11.5)
    style_ax(axD1, xgrid=False)
    axD2 = fig.add_subplot(gsD[0, 1])
    axD2.barh(0, 100 * L3["func_agree"], height=0.5, color=VERMILION, zorder=2)
    axD2.axvline(100 * L3["func_expected"], color=GOLD, linewidth=1.4,
                 linestyle="--", zorder=3)
    axD2.text(100 * L3["func_agree"] / 2, 0, "19.7%", fontsize=10,
              ha="center", va="center", color="white", fontweight="bold")
    axD2.set_yticks([])
    axD2.set_xlim(0, 50)
    axD2.set_xlabel("Functions agreeing (%)\n(1,423 rows)")
    axD2.set_title("Functions", loc="left", fontsize=11.5)
    style_ax(axD2, xgrid=False)
    fig.text(0.75, 0.46,
             "D  Level 3: across species, below chance\n"
             "(gold line = chance 0.5 for genes, expected 38.6% for "
             "functions)\n"
             "Formal verdicts: 0 agree, 1 disagree, 1,422 unclear.",
             ha="center", fontsize=10.5, fontweight="bold", color=INK)
    # One figure-level legend for panels B and C.
    fig.legend(handles=[
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white",
               markeredgecolor=GREY, markersize=7, markeredgewidth=1.2,
               label="Null mean (donor permutation)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=INK,
               markersize=7, label="Observed"),
    ], loc="lower center", bbox_to_anchor=(0.5, 0.005), ncol=2,
        frameon=False, fontsize=10)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig3_hierarchy")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")


if __name__ == "__main__":
    main()
