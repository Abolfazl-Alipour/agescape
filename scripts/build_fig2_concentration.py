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
                "n": int(r["n_donors"])}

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
                "n": int(r["n_donors"])}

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
    return out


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
        "William Gao heart, scatter",
        "William Gao heart, Shannon entropy",
        "William Gao heart, young-silent ectopic count (E2)",
        "Yazar blood, scatter",
        "Yazar blood, Shannon entropy",
        "Yazar blood, young-silent ectopic count (E2)",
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
        p = a[k]["p"]
        plabels.append(f"p {p:.2g}  (n = {a[k]['n']})" if p >= 0.001
                       else f"p {p:.1e}  (n = {a[k]['n']})")
    forest(axA, labels, effects, los, his, colors, qlabels=plabels,
           xlim=(-0.27, 0.06),
           xlabel="Change, standard deviations per decade "
                  "(negative = concentrating on fewer genes)",
           opens=opens)
    axA.set_title("A  Heart and blood: concentration falls", loc="left", fontsize=13)
    style_ax(axA)
    axA.axhline(2.5, color=INK, linewidth=0.8)
    # Horizontal legend below the x label (the panel is too crowded for
    # an in-axes legend).
    axA.legend(handles=legend_handles(), loc="upper center",
               bbox_to_anchor=(0.5, -0.22), ncol=3, frameon=False)

    # --- Panel B: brain, three stacked mini-panels in raw units --------
    # Stacked vertically (not side by side): the side-by-side layout was
    # too narrow, so the p labels spilled into the neighbouring panel.
    # Each mini-panel is full width with its own scale; s1/s2/s3 are
    # depth bands by molecules per cell (caption spells them out).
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
           qlabels=["p 0.53", "p 6.4e-05, q 0.0012"],
           xlim=(-0.0012, 0.0032),
           xlabel="Scatter (Hellinger distance per decade)",
           opens=[True, False])
    ax1.set_title("B1  Within-cell scatter", loc="left", fontsize=12)
    style_ax(ax1)
    # B2: Shannon entropy (raw units per decade).
    ax2 = fig.add_subplot(gsB[1, 0])
    forest(ax2,
           ["Pooled brain (21 types)", "Microglia"],
           [b["pooled_shannon"]["slope"], b["micro_shannon"]["slope"]],
           [b["pooled_shannon"]["lo"], b["micro_shannon"]["lo"]],
           [b["pooled_shannon"]["hi"], b["micro_shannon"]["hi"]],
           [GREY, GREY],
           qlabels=["p 0.46", "p 0.062"],
           xlim=(-0.012, 0.020),
           xlabel="Shannon entropy (units per decade)",
           opens=[True, True])
    ax2.set_title("B2  Shannon entropy", loc="left", fontsize=12)
    style_ax(ax2)
    # B3: off-program E2 (genes per cell per decade).
    ax3 = fig.add_subplot(gsB[2, 0])
    forest(ax3,
           ["Pooled brain, depth band s1", "Microglia, depth band s1",
            "Microglia, depth band s2", "Microglia, depth band s3"],
           [b["pooled_E2_s1"]["slope"], b["micro_E2_s1"]["slope"],
            b["micro_E2_s2"]["slope"], b["micro_E2_s3"]["slope"]],
           [b["pooled_E2_s1"]["lo"], b["micro_E2_s1"]["lo"],
            b["micro_E2_s2"]["lo"], b["micro_E2_s3"]["lo"]],
           [b["pooled_E2_s1"]["hi"], b["micro_E2_s1"]["hi"],
            b["micro_E2_s2"]["hi"], b["micro_E2_s3"]["hi"]],
           [GREY, VERMILION, VERMILION, GREY],
           qlabels=["p 0.96", "p 0.011, q 0.021", "p 0.010, q 0.041",
                    "p 0.090"],
           xlim=(-1.1, 2.6),
           xlabel="young-silent ectopic count (E2, genes per cell per decade)",
           opens=[True, False, False, True])
    ax3.set_title("B3  Young-silent ectopic count", loc="left", fontsize=12)
    style_ax(ax3)
    fig.text(0.5, 0.48,
             "B  Brain (Mount Sinai brain samples, 209 donors, 21 cell types):\n"
             "no overall change; microglia go the other way. Slopes are raw "
             "units per decade, not SD units.",
             ha="center", fontsize=10.5, fontweight="bold", color=INK)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig1_concentration")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")


if __name__ == "__main__":
    main()
