"""Figure 1: per-cell expression concentrates on fewer genes with age
in heart and blood, but not in brain; microglia go the other way.

Sources (all read from the repo):
  results/followup-mature-fulldepth-gao-cell-drift.csv   (scatter)
  results/followup-mature-fulldepth-gao-spread.csv       (Shannon)
  results/followup-mature-fulldepth-gao-ectopic.csv      (off-program E2)
  results/followup-mature-fulldepth-yazar-cell-drift.csv (scatter)
  results/followup-mature-fulldepth-yazar-spread.csv     (Shannon)
  results/followup-mature-fulldepth-yazar-ectopic.csv    (off-program E2)
  results/followup-mature-mssm-concentration-pooled.csv  (brain, pooled)
  results/followup-mature-mssm-concentration-slopes.csv  (brain, microglia)
  reports/followup-mature-fulldepth.md and
  reports/followup-mature-mssm-concentration.md (the values the script
  asserts against)

Panel A uses the primary stratified-global rows
(model_spec == 'stratified_global_primary'), in SD units per decade,
exactly the rows the reports quote. The looser off-program count (E1)
is reported nowhere and does not appear.
Panel B uses raw slopes per decade (not SD units), so it cannot share
Panel A's axis. Pooled brain CIs come from the pooled file's
ci95_low_raw / ci95_high_raw columns; microglia CIs from the slopes
file's same columns.

Self-containment (Dec 5, 2026): every forest row prints its slope,
95 percent interval, p value (and q where it exists) and donor count
as text, so the numbers do not have to be read off the axis. The
donor note under panel A explains why the fitted n (105 Gao et al., 925
Yazar et al.) is smaller than the selected mature donor counts (109, 932):
reports/followup-mature-fulldepth.md lines 19 to 23 show the
stratified-global fit drops 4 Gao et al. and 7 Yazar et al. donors.
"""
import sys
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
sys.path.insert(0, str(REPO / "scripts"))
from figstyle import (BLUE, VERMILION, GREEN, GREY, GOLD, INK, style_ax,
                      forest, save_fig, legend_handles)

# (cohort, measure, expected slope in SD per decade, expected p) from the
# reports. The script reads the CSV row and asserts it matches.
EXPECTED = {
    ("gao", "scatter"): (-0.0723, 0.04103, 105),
    ("gao", "shannon"): (-0.1001, 0.05390, 105),
    ("gao", "E2"): (-0.1269, 0.03112, 103),
    ("yazar", "scatter"): (-0.0197, 6.685e-05, 925),
    ("yazar", "shannon"): (-0.0298, 0.00365, 925),
    ("yazar", "E2"): (-0.0327, 0.00309, 919),
}
FILES = {
    "scatter": "cell-drift.csv",
    "shannon": "spread.csv",
    "E2": "ectopic.csv",
}


def load_panel_a():
    rows = {}
    for cohort in ("gao", "yazar"):
        for measure in ("scatter", "shannon", "E2"):
            f = REPO / "results" / f"followup-mature-fulldepth-{cohort}-{FILES[measure]}"
            d = pd.read_csv(f)
            d = d[(d["model_spec"] == "stratified_global_primary") &
                  (d["is_stratified_global"] == True)]
            if measure == "scatter":
                d = d[(d["metric"] == "scatter") &
                      (d["depth_mode"] == "full_depth")]
            elif measure == "shannon":
                d = d[(d["metric"] == "shannon") &
                      (d["depth_mode"] == "full_depth")]
            else:
                d = d[(d["metric"] == "mean_ectopic_count") &
                      (d["gene_set"] == "E2_stratum") &
                      (d["depth_mode"] == "bounded_depth_strata")]
            assert len(d) == 1, (cohort, measure, len(d))
            r = d.iloc[0]
            exp_slope, exp_p, exp_n = EXPECTED[(cohort, measure)]
            slope = float(r["slope_sd_per_decade"])
            p = float(r["pvalue"])
            assert abs(slope - exp_slope) < 0.0005, (cohort, measure, slope)
            assert abs(p - exp_p) / max(exp_p, 1e-9) < 0.02, (cohort, measure, p)
            assert int(r["n_donors"]) == exp_n, (cohort, measure, r["n_donors"])
            rows[(cohort, measure)] = {
                "slope": slope,
                "lo": float(r["ci95_low_sd"]),
                "hi": float(r["ci95_high_sd"]),
                "p": p,
                "n": int(r["n_donors"]),
            }
    return rows


def load_panel_b():
    pooled = pd.read_csv(REPO / "results" /
                         "followup-mature-mssm-concentration-pooled.csv")
    pooled = pooled[(pooled["group"] == "All_Cells") &
                    (pooled["is_pooled"] == True)]
    slopes = pd.read_csv(REPO / "results" /
                         "followup-mature-mssm-concentration-slopes.csv")
    micro = slopes[slopes["group"] == "microglial cell"]

    def pooled_row(metric, stratum=None):
        d = pooled[pooled["metric"] == metric]
        if stratum is not None:
            d = d[d["stratum"] == stratum]
        assert len(d) == 1, (metric, stratum, len(d))
        r = d.iloc[0]
        return {"slope": float(r["slope_raw_per_decade"]),
                "lo": float(r["ci95_low_raw"]),
                "hi": float(r["ci95_high_raw"]),
                "p": float(r["pvalue"]),
                "q": float(r["q_bh_within_slice"]),
                "n": int(r["n_donors"]),
                "n_cells": int(r["n_cells"])}

    def micro_row(metric, stratum=None):
        d = micro[micro["metric"] == metric]
        if stratum is not None:
            d = d[d["stratum"] == stratum]
        assert len(d) == 1, (metric, stratum, len(d))
        r = d.iloc[0]
        return {"slope": float(r["slope_raw_per_decade"]),
                "lo": float(r["ci95_low_raw"]),
                "hi": float(r["ci95_high_raw"]),
                "p": float(r["pvalue"]),
                "q": float(r["q_bh_within_slice"]),
                "n": int(r["n_donors"]),
                "n_cells": int(r["n_cells"])}

    out = {
        "pooled_scatter": pooled_row("scatter"),
        "pooled_shannon": pooled_row("shannon"),
        "pooled_E2_s1": pooled_row("E2_stratum", "s1_1500_2500"),
        "micro_scatter": micro_row("scatter"),
        "micro_shannon": micro_row("shannon"),
        "micro_E2_s1": micro_row("E2_stratum", "s1_1500_2500"),
        "micro_E2_s2": micro_row("E2_stratum", "s2_2500_4500"),
        "micro_E2_s3": micro_row("E2_stratum", "s3_4500_9000"),
    }
    # Assert against the report values (slopes, p, q).
    assert abs(out["micro_scatter"]["slope"] - 0.001707) < 1e-5
    assert abs(out["micro_scatter"]["q"] - 0.00121) < 1e-4
    assert abs(out["micro_E2_s1"]["slope"] - 1.2637) < 1e-3
    assert abs(out["micro_E2_s2"]["slope"] - 1.1810) < 1e-3
    assert abs(out["pooled_scatter"]["p"] - 0.528) < 0.01
    assert abs(out["pooled_shannon"]["p"] - 0.464) < 0.01
    assert out["micro_scatter"]["n"] == 196
    assert out["micro_scatter"]["n_cells"] == 36721
    assert out["pooled_scatter"]["n"] == 209
    assert out["pooled_E2_s1"]["n"] == 155
    assert out["micro_E2_s1"]["n"] == 117
    assert out["micro_E2_s2"]["n"] == 171
    assert out["micro_E2_s3"]["n"] == 135
    return out


def _fmt_p(p):
    return f"p {p:.2g}" if p >= 0.001 else f"p {p:.1e}"


def _slope_label(r, nd=3):
    """Slope with its 95 percent interval, printed as text on the row."""
    return (f"slope {r['slope']:+.{nd}f} "
            f"(95% CI {r['lo']:+.{nd}f} to {r['hi']:+.{nd}f})")


def main():
    a = load_panel_a()
    b = load_panel_b()

    fig = plt.figure(figsize=(7.2, 10.0))
    gs = GridSpec(2, 1, height_ratios=[6, 8], hspace=0.8, figure=fig)
    fig.suptitle("Per-cell expression concentrates on fewer genes with age",
                 fontsize=14, fontweight="bold", y=0.995)

    # --- Panel A: heart + blood forest, SD per decade ------------------
    axA = fig.add_subplot(gs[0, 0])
    labels = [
        "Gao et al. heart, scatter",
        "Gao et al. heart, Shannon entropy",
        "Gao et al. heart, mature-silent ectopic count",
        "Yazar et al. blood, scatter",
        "Yazar et al. blood, Shannon entropy",
        "Yazar et al. blood, mature-silent ectopic count",
    ]
    keys = [("gao", "scatter"), ("gao", "shannon"), ("gao", "E2"),
            ("yazar", "scatter"), ("yazar", "shannon"), ("yazar", "E2")]
    effects = [a[k]["slope"] for k in keys]
    los = [a[k]["lo"] for k in keys]
    his = [a[k]["hi"] for k in keys]
    sig = [a[k]["p"] < 0.05 for k in keys]
    colors = [BLUE if s else GREY for s in sig]
    opens = [not s for s in sig]
    plabels = []
    for k in keys:
        r = a[k]
        plabels.append(f"{_slope_label(r)}, {_fmt_p(r['p'])} (n = {r['n']})")
    forest(axA, labels, effects, los, his, colors, qlabels=plabels,
           xlim=(-0.27, 0.06),
           xlabel="Change, standard deviations (SD) per decade "
                  "(negative = concentrating on fewer genes)",
           opens=opens)
    axA.set_title("A  Heart and blood: concentration falls with age",
                  loc="left", fontsize=13)
    style_ax(axA)
    axA.axhline(2.5, color=INK, linewidth=0.8)
    # Horizontal legend below the x label (the panel is too crowded for
    # an in-axes legend).
    axA.legend(handles=legend_handles(), loc="upper center",
               bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)
    # Donor-count note: the fitted n is smaller than the selected
    # mature donor counts because the stratified-global fit drops donors
    # (see the module docstring for the source).
    fig.text(0.5, 0.525,
             "n = donors in the fitted stratified-global model. Selected mature donors: "
             "109 Gao et al. heart, 932 Yazar et al. blood. 4 Gao et al. and 7 Yazar et al. donors drop out of that fit;\n"
             "the mature-silent ectopic count depth-band rows use 103 Gao et al. heart and 919 Yazar et al. blood donors.",
             ha="center", fontsize=9.5, color=INK)

    # --- Panel B: brain, three stacked mini-panels in raw units --------
    # Stacked vertically (not side by side): the side-by-side layout was
    # too narrow, so the p labels spilled into the neighbouring panel.
    # Each mini-panel is full width with its own scale; the depth bands
    # are by molecules per cell (footnote states the unit).
    from matplotlib.gridspec import GridSpecFromSubplotSpec
    gsB = GridSpecFromSubplotSpec(3, 1, subplot_spec=gs[1, 0],
                                  height_ratios=[2, 2, 4], hspace=0.9)
    # B1: scatter (Hellinger distance per decade).
    ax1 = fig.add_subplot(gsB[0, 0])
    forest(ax1,
           ["Pooled brain (21 types)", "Microglia"],
           [b["pooled_scatter"]["slope"], b["micro_scatter"]["slope"]],
           [b["pooled_scatter"]["lo"], b["micro_scatter"]["lo"]],
           [b["pooled_scatter"]["hi"], b["micro_scatter"]["hi"]],
           [GREY, VERMILION],
           qlabels=[f"{_slope_label(b['pooled_scatter'], nd=4)}, "
                    f"{_fmt_p(b['pooled_scatter']['p'])} (n = 209)",
                    f"{_slope_label(b['micro_scatter'], nd=4)}, "
                    f"{_fmt_p(b['micro_scatter']['p'])}, q {b['micro_scatter']['q']:.4f} "
                    f"(n = 196 donors, 36,721 cells)"],
           xlim=(-0.0012, 0.0032),
           xlabel="Scatter (Hellinger distance per decade)",
           opens=[True, False])
    ax1.set_title("B1  Within-cell scatter: pooled null, microglia rise",
                  loc="left", fontsize=12)
    style_ax(ax1)
    # B2: Shannon entropy (raw units per decade; Shannon entropy has no
    # unit, so the axis says so instead of "units per decade").
    ax2 = fig.add_subplot(gsB[1, 0])
    forest(ax2,
           ["Pooled brain (21 types)", "Microglia"],
           [b["pooled_shannon"]["slope"], b["micro_shannon"]["slope"]],
           [b["pooled_shannon"]["lo"], b["micro_shannon"]["lo"]],
           [b["pooled_shannon"]["hi"], b["micro_shannon"]["hi"]],
           [GREY, GREY],
           qlabels=[f"{_slope_label(b['pooled_shannon'], nd=4)}, "
                    f"{_fmt_p(b['pooled_shannon']['p'])} (n = 209)",
                    f"{_slope_label(b['micro_shannon'], nd=4)}, "
                    f"{_fmt_p(b['micro_shannon']['p'])} (n = 196)"],
           xlim=(-0.012, 0.020),
           xlabel="Shannon entropy (no units, per decade)",
           opens=[True, True])
    ax2.set_title("B2  Shannon entropy: no change", loc="left", fontsize=12)
    style_ax(ax2)
    # B3: off-program E2 (genes per cell per decade). Depth bands are
    # by molecules per cell, stated in the footnote below the panel.
    ax3 = fig.add_subplot(gsB[2, 0])
    forest(ax3,
           ["Pooled brain, the 1,500-to-2,500 band",
            "Microglia, the 1,500-to-2,500 band",
            "Microglia, the 2,500-to-4,500 band",
            "Microglia, the 4,500-to-9,000 band"],
           [b["pooled_E2_s1"]["slope"], b["micro_E2_s1"]["slope"],
            b["micro_E2_s2"]["slope"], b["micro_E2_s3"]["slope"]],
           [b["pooled_E2_s1"]["lo"], b["micro_E2_s1"]["lo"],
            b["micro_E2_s2"]["lo"], b["micro_E2_s3"]["lo"]],
           [b["pooled_E2_s1"]["hi"], b["micro_E2_s1"]["hi"],
            b["micro_E2_s2"]["hi"], b["micro_E2_s3"]["hi"]],
           [GREY, VERMILION, VERMILION, GREY],
           qlabels=[f"{_slope_label(b['pooled_E2_s1'])}, "
                    f"{_fmt_p(b['pooled_E2_s1']['p'])} (n = 155)",
                    f"{_slope_label(b['micro_E2_s1'])}, "
                    f"{_fmt_p(b['micro_E2_s1']['p'])}, q {b['micro_E2_s1']['q']:.3f} (n = 117)",
                    f"{_slope_label(b['micro_E2_s2'])}, "
                    f"{_fmt_p(b['micro_E2_s2']['p'])}, q {b['micro_E2_s2']['q']:.3f} (n = 171)",
                    f"{_slope_label(b['micro_E2_s3'])}, "
                    f"{_fmt_p(b['micro_E2_s3']['p'])} (n = 135)"],
           xlim=(-1.1, 2.6),
           xlabel="mature-silent ectopic count (genes per cell per decade)",
           opens=[True, False, False, True])
    ax3.set_title("B3  Mature-silent ectopic count: microglia rise in two depth bands",
                  loc="left", fontsize=12)
    style_ax(ax3)
    fig.text(0.5, 0.48,
             "B  Brain (Mount Sinai School of Medicine (MSSM), 209 donors, 21 cell types):\n"
             "no overall change; microglia go the other way. Slopes are raw "
             "units per decade, not standard-deviation (SD) units.\n"
             "Only 19 of 21 types fitted for scatter and Shannon: T cells and "
             "smooth muscle cells (7 donors each) not fitted.",
             ha="center", fontsize=10.5, fontweight="bold", color=INK)
    fig.text(0.5, 0.005,
             "q = false-discovery-rate-adjusted p value (FDR). Vertical line at 0 = no change.\n"
             "Other pooled depth bands also null: the 2,500-to-4,500 band p 0.36, "
             "the 4,500-to-9,000 band p 0.42, the 9,000-to-18,000 band p 0.48.\n"
             "Depth bands are by molecules per cell. "
             "The cross-lineage marker leakage count is not plotted.",
             ha="center", fontsize=9.5, color=INK)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig1_concentration")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")


if __name__ == "__main__":
    main()
