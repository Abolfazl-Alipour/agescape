"""Figure 2: agreement across comparison levels (Levels 0-3).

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
    - fly and worm Level 1 (not in the CSVs); hard-coded here with that
      citation, asserted against the tex
  results/followup-mature-matched-p1m.csv
  results/followup-mature-matched-p1m-pathways.csv
  results/followup-mature-matched-p1m-pathways-summary.csv
    - all Level 3 numbers, read by load_level3() (previously hard-coded
      from the reports; the old values are kept as assertions there)
  report/plos-one/final-plos-one.tex, hierarchy subsection (lines 354-368)

Self-containment (Dec 5, 2026): every panel prints its key numbers
as text. Panel A prints the concentration shares (mouse 96 percent
in 3 limb-muscle units, human 50 percent in 3 MSSM brain units, worm
98 percent in embryonic and germline cells) and the per-species
sample sizes. Panels B and C print the observed and null
correlations, the p values, and the pair, unit, and donor or pool
counts. Panel D prints the floored gene agreement (0.391, 27 matched
pairs, 294 pair-gene rows) and names the unfloored value (0.388, 28
pairs, 299 rows) so the caption pair count (28) is not confused with
the floored count (27). MSSM is Mount Sinai School of Medicine.
FDR is false discovery rate.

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
LIGHT_GREY = "#CCCCCC"
# Level 1 fly, from the hierarchy report (cited in load_levels12).
# Worm Level 1 is read from the level2 CSV (single stratum).
L1_EXTRA = {
    "Fly": (0.2191, 0.0381, 0.0010, 99, 72),
}
# Level 3 numbers, previously hard-coded here from the reports. These are
# the values the figure used before load_level3() read them from the CSVs;
# load_level3() asserts the CSV-derived values equal them, so a future CSV
# change fails loudly instead of silently moving the figure. The tex
# sources are lines 364, 368, 715-717; the reports are
# reports/followup-mature-matched-p1m.md (pooled 0.391156 floored over 294
# pair-gene rows, 0.387960 unfloored over 299) and
# reports/followup-mature-matched-p1m-pathways.md.
PREVIOUS_L3 = {
    "gene_agree": 0.391, "gene_agree_unfloored": 0.388,
    "gene_chance": 0.5, "n_pairs": 28,
    "func_agree": 0.197, "func_expected": 0.386, "n_funcs": 1423,
    "n_agree": 0, "n_disagree": 0, "n_unclear": 1423, "n_agree_rows": 280,
}


def load_level3():
    """Read the Level 3 numbers from the committed CSVs.

    Matched genes (results/followup-mature-matched-p1m.csv): the pooled
    sign agreement is the pair-gene-row-weighted mean of the per-pair
    sign_agreement_fraction, weighted by n_human_genes_tested, per arm.
    That weighting reproduces the pooled definition in
    scripts/run_mature_matched_p1m.py::pooled_observed, which concatenates
    the per-pair gene rows (294 floored, 299 unfloored). n_pairs is the
    unfloored pair count (28); the floored arm has 27 pairs. The figure
    plots the floored agreement (0.391) against the 0.5 chance line, the
    same pairing the tex uses on lines 364 and 368.

    Pathways (results/followup-mature-matched-p1m-pathways-summary.csv and
    results/followup-mature-matched-p1m-pathways.csv): the formal verdicts
    (agree / disagree / unclear of testable rows) come from the summary
    "all" row. The direction count counts testable rows whose mouse mean
    log2FC and human mean slope have the same sign (no testable row has
    an exactly zero mean on either side). The expected share under
    independence is P(mouse up) * P(human up) + P(mouse down) *
    P(human down) over the same testable rows.
    """
    matched = pd.read_csv(REPO / "results" /
                          "followup-mature-matched-p1m.csv")
    pooled, n_pairs, n_rows = {}, {}, {}
    for arm in ("floored", "unfloored"):
        sub = matched[matched["arm"] == arm]
        n_pairs[arm] = len(sub)
        with_genes = sub[sub["sign_agreement_fraction"].notna()]
        w = with_genes["n_human_genes_tested"].astype(float)
        n_rows[arm] = int(w.sum())
        pooled[arm] = float((with_genes["sign_agreement_fraction"] * w).sum()
                            / w.sum())
    assert n_pairs == {"floored": 27, "unfloored": 28}, n_pairs
    assert n_rows == {"floored": 294, "unfloored": 299}, n_rows

    summary = pd.read_csv(REPO / "results" /
                          "followup-mature-matched-p1m-pathways-summary.csv")
    all_row = summary[summary["set"] == "all"].iloc[0]
    n_funcs = int(all_row["n_testable_rows"])
    n_agree = int(all_row["n_agree"])
    n_disagree = int(all_row["n_disagree"])
    n_unclear = int(all_row["n_unclear"])

    pw = pd.read_csv(REPO / "results" /
                     "followup-mature-matched-p1m-pathways.csv",
                     usecols=["mouse_mean_log2FC", "human_mean_slope",
                              "testable"])
    testable = pw[pw["testable"].astype(str).str.lower() == "true"]
    assert len(testable) == n_funcs, (len(testable), n_funcs)
    mouse_up = (testable["mouse_mean_log2FC"] > 0).mean()
    human_up = (testable["human_mean_slope"] > 0).mean()
    expected = mouse_up * human_up + (1 - mouse_up) * (1 - human_up)
    n_agree_rows = int(((testable["mouse_mean_log2FC"] > 0)
                        == (testable["human_mean_slope"] > 0)).sum())

    l3 = {
        "gene_agree": pooled["floored"],
        "gene_agree_unfloored": pooled["unfloored"],
        "gene_chance": 0.5, "n_pairs": n_pairs["unfloored"],
        "n_pairs_floored": n_pairs["floored"],
        "n_rows_floored": n_rows["floored"],
        "n_rows_unfloored": n_rows["unfloored"],
        "func_agree": n_agree_rows / n_funcs, "func_expected": expected,
        "n_funcs": n_funcs, "n_agree": n_agree, "n_disagree": n_disagree,
        "n_unclear": n_unclear, "n_agree_rows": n_agree_rows,
    }
    # CSV-derived values must equal the previously hard-coded values
    # (tex rounding: 0.391 / 0.388 / 19.7% / 38.6%). If any differs, the
    # figure must NOT silently move: fix the CSV or the tex first.
    assert abs(l3["gene_agree"] - PREVIOUS_L3["gene_agree"]) < 5e-4, l3
    assert abs(l3["gene_agree_unfloored"]
               - PREVIOUS_L3["gene_agree_unfloored"]) < 5e-4, l3
    assert l3["n_pairs"] == PREVIOUS_L3["n_pairs"], l3
    assert abs(l3["func_agree"] - PREVIOUS_L3["func_agree"]) < 5e-4, l3
    assert abs(l3["func_expected"] - PREVIOUS_L3["func_expected"]) < 5e-4, l3
    assert l3["n_funcs"] == PREVIOUS_L3["n_funcs"], l3
    assert l3["n_agree"] == PREVIOUS_L3["n_agree"], l3
    assert l3["n_disagree"] == PREVIOUS_L3["n_disagree"], l3
    assert l3["n_unclear"] == PREVIOUS_L3["n_unclear"], l3
    assert l3["n_agree_rows"] == PREVIOUS_L3["n_agree_rows"], l3
    return l3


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
    # Level 1 entries are dicts: observed and null correlations, p,
    # pair count (None where the source gives none), unit count,
    # donor or pool count, and the null 95 percent interval where the
    # concordance file carries one (mouse and human only).
    l1 = {}
    for _, r in cd.iterrows():
        scope = str(r["species_scope"])
        if scope == "Mouse, within tissue":
            l1["Mouse"] = {"obs": float(r["observed"]),
                           "null": float(r["null_mean"]),
                           "p": float(r["p_value"]),
                           "n_pairs": None, "n_units": 59,
                           "n_donors": 14,
                           "null_ci": (float(r["null_ci95_low"]),
                                       float(r["null_ci95_high"]))}
        elif scope == "Human, within cohort":
            l1["Human"] = {"obs": float(r["observed"]),
                           "null": float(r["null_mean"]),
                           "p": float(r["p_value"]),
                           "n_pairs": None, "n_units": 127,
                           "n_donors": 416,
                           "null_ci": (float(r["null_ci95_low"]),
                                       float(r["null_ci95_high"]))}
    lvl2 = {}
    for _, r in l2.iterrows():
        if r["species"] == "Mouse" and r["scope"] == "cross_tissue":
            lvl2["Mouse"] = {"obs": float(r["observed_mean_pearson"]),
                             "null": float(r["joint_null_mean"]),
                             "p": float(r["joint_p_greater"]),
                             "n_pairs": int(r["n_pairs"]),
                             "n_units": int(r["n_units"]),
                             "n_donors": int(r["n_donors_or_pools"])}
        if r["species"] == "Human" and r["scope"] == "cross_cohort":
            lvl2["Human"] = {"obs": float(r["observed_mean_pearson"]),
                             "null": float(r["joint_null_mean"]),
                             "p": float(r["joint_p_greater"]),
                             "n_pairs": int(r["n_pairs"]),
                             "n_units": int(r["n_units"]),
                             "n_donors": int(r["n_donors_or_pools"])}
        if r["species"] == "Fruit fly" and r["scope"] == "cross_stratum_head_body":
            lvl2["Fly"] = {"obs": float(r["observed_mean_pearson"]),
                           "null": float(r["joint_null_mean"]),
                           "p": float(r["joint_p_greater"]),
                           "n_pairs": int(r["n_pairs"]),
                           "n_units": int(r["n_units"]),
                           "n_donors": int(r["n_donors_or_pools"])}
        if r["species"] == "C. elegans" and r["scope"] == "single_stratum_level1_is_level2":
            # Worm has a single stratum, so Level 1 is Level 2.
            l1["Worm"] = {"obs": float(r["observed_mean_pearson"]),
                          "null": float(r["joint_null_mean"]),
                          "p": float(r["joint_p_greater"]),
                          "n_pairs": int(r["n_pairs"]),
                          "n_units": int(r["n_units"]),
                          "n_donors": int(r["n_donors_or_pools"]),
                          "null_ci": None}
    # Fly Level 1 is not in either CSV; it is in the hierarchy report
    # (reports/followup-mature-concordance-hierarchy.md, line 111).
    obs, null, p, n_units, n_pools = L1_EXTRA["Fly"]
    l1["Fly"] = {"obs": obs, "null": null, "p": p, "n_pairs": None,
                 "n_units": n_units, "n_donors": n_pools, "null_ci": None}
    # Assert the CSV rows against the tex and the hierarchy report.
    assert abs(l1["Mouse"]["obs"] - 0.2105) < 1e-4 and abs(l1["Mouse"]["p"] - 0.0220) < 1e-3
    assert abs(l1["Human"]["obs"] - 0.1793) < 1e-4 and abs(l1["Human"]["p"] - 0.8152) < 1e-3
    assert abs(l1["Worm"]["obs"] - 0.3621) < 1e-4 and abs(l1["Worm"]["p"] - 0.0120) < 1e-3
    assert abs(lvl2["Mouse"]["obs"] - 0.0604) < 1e-4 and abs(lvl2["Mouse"]["p"] - 0.1029) < 1e-3
    assert abs(lvl2["Human"]["obs"] - 0.0139) < 1e-4 and abs(lvl2["Human"]["p"] - 0.0729) < 1e-3
    assert abs(lvl2["Fly"]["obs"] - 0.0867) < 1e-4 and abs(lvl2["Fly"]["p"] - 0.0020) < 1e-3
    # Sample sizes, from the level2 file and the hierarchy report
    # (lines 108 to 112, 138 to 144): mouse 14 mice, human 416 donors,
    # fly 72 pools, worm 9 pools.
    assert lvl2["Mouse"]["n_pairs"] == 1451
    assert lvl2["Mouse"]["n_units"] == 59 and lvl2["Mouse"]["n_donors"] == 14
    assert lvl2["Human"]["n_pairs"] == 6675
    assert lvl2["Human"]["n_units"] == 127 and lvl2["Human"]["n_donors"] == 416
    assert lvl2["Fly"]["n_pairs"] == 2016
    assert lvl2["Fly"]["n_units"] == 92 and lvl2["Fly"]["n_donors"] == 72
    assert l1["Worm"]["n_pairs"] == 45
    assert l1["Worm"]["n_units"] == 10 and l1["Worm"]["n_donors"] == 9
    assert l1["Mouse"]["n_units"] == 59 and l1["Mouse"]["n_donors"] == 14
    assert l1["Human"]["n_units"] == 127 and l1["Human"]["n_donors"] == 416
    assert l1["Fly"]["n_units"] == 99 and l1["Fly"]["n_donors"] == 72
    assert abs(l1["Mouse"]["null_ci"][0] - 0.101241) < 1e-6
    assert abs(l1["Mouse"]["null_ci"][1] - 0.205516) < 1e-6
    assert abs(l1["Human"]["null_ci"][0] - 0.153770) < 1e-6
    assert abs(l1["Human"]["null_ci"][1] - 0.286118) < 1e-6
    return l1, lvl2


def obs_null_panel(ax, data, order, title, xmax, qlabel_x=None,
                   title_size=13, footnote=None):
    """Observed (filled, species colour) vs null mean (open grey circle).
    No per-panel legend: one figure-level legend sits at the bottom.
    `qlabel_x` places the p/verdict labels just right of the longest
    data point instead of at the panel edge, so they do not spill into
    the neighbouring panel. Each row prints its observed and null
    correlations on one line and its p value and verdict on the next.
    `footnote` is a small sample-size note printed under the x label.
    """
    y = np.arange(len(order) - 1, -1, -1, dtype=float)
    for yi, sp in zip(y, order):
        d = data[sp]
        obs, null, p = d["obs"], d["null"], d["p"]
        c = SPECIES_COLOR[sp]
        ax.plot([null, obs], [yi, yi], color=GREY, linewidth=1.2, zorder=1)
        ax.plot([null], [yi], marker="o", markersize=6, color=GREY,
                markerfacecolor="white", markeredgewidth=1.2, zorder=2)
        ax.plot([obs], [yi], marker="o", markersize=7, color=c,
                markeredgecolor="white", markeredgewidth=0.7, zorder=3)
        verdict = "agreement" if p < 0.05 else "null"
        vc = GREEN if p < 0.05 else GREY
        xq = qlabel_x if qlabel_x is not None else xmax
        ax.text(xq, yi, f"obs {obs:.3f}, null {null:.3f}\n"
                f"p {p:.3g} ({verdict})", va="center", ha="left",
                fontsize=9.5, color=vc, fontweight="bold")
    ax.set_yticks(y)
    ax.set_yticklabels(order, fontsize=10.5)
    ax.set_xlim(0, xmax)
    ax.set_xlabel("Mean Pearson correlation of per-gene age slopes")
    ax.set_title(title, loc="left", fontsize=title_size)
    style_ax(ax)
    if footnote is not None:
        ax.text(0, -0.44, footnote, transform=ax.transAxes, ha="left",
                va="top", fontsize=8.5, color=INK)


def main():
    l0 = load_level0()
    l1, l2 = load_levels12()
    l3 = load_level3()

    fig = plt.figure(figsize=(7.2, 9.2))
    gs = GridSpec(2, 2, hspace=1.05, wspace=0.55, figure=fig)
    fig.subplots_adjust(bottom=0.13, top=0.93)
    fig.suptitle("How agreement changes as the comparison widens",
                 fontsize=14, fontweight="bold", y=0.995)

    # --- A: Level 0, share of units with at least one significant gene --
    # The count text goes inside wide bars (white) and outside narrow
    # ones, so nothing is clipped. The top-unit concentration shares
    # are printed in the footnote under the panel, not left to the
    # caption alone.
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
    axA.set_title("A  Per-cell-type: broad only in fly",
                  loc="left", fontsize=13)
    style_ax(axA, xgrid=False)
    axA.xaxis.grid(True, color="#E5E5E5", linewidth=0.7)
    axA.text(0, -0.44,
             "96% of mouse genes in 3 limb-muscle units;\n"
             "50% of human genes in 3 MSSM brain units;\n"
             "98% of worm genes in embryonic and germline cells;\n"
             "fly broad (87 of 99 units). Significant = at least one gene\n"
             "at false-discovery-rate (FDR) q below 0.05.\n"
             "Mouse 14 mice; human 416 donors; fly 72 pools; worm 9 pools.",
             transform=axA.transAxes, ha="left", va="top", fontsize=8.5,
             color=INK)

    # --- B: Level 1, within one tissue/cohort ----------------------------
    axB = fig.add_subplot(gs[0, 1])
    obs_null_panel(axB, l1, ["Mouse", "Human", "Fly", "Worm"],
                   "B  Within-tissue: agreement, not in human",
                   xmax=0.62, qlabel_x=0.40,
                   footnote="Mouse 59 units, 14 mice; human 127 units, 416 donors;\n"
                            "fly 99 units, 72 pools; worm 45 pairs, 10 units, 9 pools.\n"
                            "Null 95% intervals: mouse 0.101 to 0.206;\n"
                            "human 0.154 to 0.286 (none in sources for fly or worm).")

    # --- C: Level 2, across tissues/cohorts of one species ---------------
    # The worm single-stratum note is printed under the panel, not
    # left to the caption. The p labels sit just right of the longest
    # data point (0.10), not at the panel edge, so they do not spill
    # into panel D.
    axC = fig.add_subplot(gs[1, 0])
    obs_null_panel(axC, l2, ["Mouse", "Human", "Fly"],
                   "C  Whole-species: only fly agrees",
                   xmax=0.22, qlabel_x=0.10,
                   footnote="Mouse 1,451 pairs, 59 units, 14 mice; human 6,675 pairs,\n"
                            "127 units, 416 donors; fly 2,016 pairs, 92 units, 72 pools.\n"
                            "Worm has a single stratum, so its within-tissue result is its whole-species result.")

    # --- D: Level 3, across species: below chance ------------------------
    # The gold dashed line is the chance level; it is named in the panel
    # title, not with a floating text that collides with the title.
    # The top row keeps the two direction-only bars (genes, functions).
    # The Functions panel is wider than the Genes panel, and its value
    # label is one point smaller, so "19.7%" fits inside its bar: at
    # equal widths the label clipped at the left spine. The bottom row
    # is a stacked bar of the formal pathway verdicts, so the 1,423
    # unclear rows are the dominant visual segment instead of a small
    # text line: 0 agree and 0 disagree are too small to see at this
    # scale, and the counts are carried in the axis label. The bottom
    # bar carries no title of its own: the axis label names the
    # verdicts, and a title here collided with the row above it.
    gsD = GridSpecFromSubplotSpec(2, 2, subplot_spec=gs[1, 1],
                                  height_ratios=[1, 0.9], hspace=1.6,
                                  wspace=1.1, width_ratios=[1, 1.3])
    axD1 = fig.add_subplot(gsD[0, 0])
    axD1.barh(0, l3["gene_agree"], height=0.5, color=VERMILION, zorder=2)
    axD1.axvline(l3["gene_chance"], color=GOLD, linewidth=1.4,
                 linestyle="--", zorder=3)
    axD1.text(l3["gene_agree"] / 2, 0, f"{l3['gene_agree']:.3f}", fontsize=10,
              ha="center", va="center", color="white", fontweight="bold")
    axD1.text(l3["gene_chance"], 0, "chance 0.5", fontsize=8.5,
              color=GOLD, ha="center", va="center", rotation=90,
              bbox=dict(facecolor="white", edgecolor="none", pad=1))
    axD1.set_yticks([])
    axD1.set_xlim(0, 0.62)
    # The plotted value is the floored agreement: 27 matched pairs over
    # 294 pair-gene rows. The caption pair count (28) is the unfloored
    # count, named on the third line so the two are not confused.
    axD1.set_xlabel("Sign agreement\n"
                    f"{l3['n_pairs_floored']} pairs floored, "
                    f"{l3['n_rows_floored']} rows\n"
                    f"unfloored {l3['gene_agree_unfloored']:.3f}, "
                    f"{l3['n_pairs']} pairs", fontsize=8.5)
    axD1.set_title("Genes", loc="left", fontsize=11.5)
    style_ax(axD1, xgrid=False)
    axD2 = fig.add_subplot(gsD[0, 1])
    axD2.barh(0, 100 * l3["func_agree"], height=0.5, color=VERMILION, zorder=2)
    axD2.axvline(100 * l3["func_expected"], color=GOLD, linewidth=1.4,
                 linestyle="--", zorder=3)
    axD2.text(100 * l3["func_agree"] / 2, 0,
              f"{100 * l3['func_agree']:.1f}%", fontsize=9,
              ha="center", va="center", color="white", fontweight="bold")
    axD2.text(100 * l3["func_expected"], 0, "expected 38.6%",
              fontsize=8.5, color=GOLD, ha="center", va="center", rotation=90,
              bbox=dict(facecolor="white", edgecolor="none", pad=1))
    axD2.set_yticks([])
    axD2.set_xlim(0, 50)
    axD2.set_xlabel("Functions agreeing (%)\n"
                    f"{l3['n_funcs']:,} rows, {l3['n_agree_rows']} agree",
                    fontsize=8.5)
    axD2.set_title("Functions", loc="left", fontsize=11.5)
    style_ax(axD2, xgrid=False)
    axD3 = fig.add_subplot(gsD[1, :])
    axD3.barh(0, l3["n_agree"], left=0, height=0.5, color=GREEN, zorder=2)
    axD3.barh(0, l3["n_disagree"], left=l3["n_agree"], height=0.5,
              color=VERMILION, zorder=2)
    axD3.barh(0, l3["n_unclear"],
              left=l3["n_agree"] + l3["n_disagree"], height=0.5,
              color=LIGHT_GREY, zorder=2)
    axD3.text(l3["n_funcs"] / 2, 0,
              f"{l3['n_unclear']:,} unclear "
              f"({100 * l3['n_unclear'] / l3['n_funcs']:.1f}%)",
              ha="center", va="center", fontsize=10, fontweight="bold",
              color=INK)
    axD3.set_yticks([])
    axD3.set_xlim(0, l3["n_funcs"])
    axD3.set_xlabel(f"Formal verdicts: {l3['n_agree']} agree, "
                    f"{l3['n_disagree']} disagree, {l3['n_unclear']:,} "
                    "unclear")
    style_ax(axD3, xgrid=False)
    fig.text(0.75, 0.435,
             "D  Cross-species: below chance\n"
             "(gold line = chance 0.5 for genes, expected "
             f"{100 * l3['func_expected']:.1f}% for functions)",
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
    pdf, png = save_fig(fig, OUT, "fig2_hierarchy")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")


if __name__ == "__main__":
    main()
