"""Figure 5: whole-profile drift and disorder do not rise in general.

Sources (all read from the repo):
  results/followup-mature-drift-mouse.csv
    - overall (global, linear_log_umi) and per-organ (per_tissue,
      linear_log_umi, depth == 'full') Hellinger drift slopes
  results/followup-mature-drift-human.csv
    - overall (global) drift slopes under each depth model
  results/followup-mature-block1-residual-dispersion.csv
    - naive CD4 residual-dispersion slopes (primary, reweighted,
      unadjusted, rarefied) and the per-type verdict counts
  report/plos-one/final-plos-one.tex, disorder subsection
    - the debiased CD4 slope (Bayesian interval; tex line 394) and the
      gene-coordination verdict counts (Gao et al. 0/6/7; Yazar et al. 0/6/10/12)

The Bayesian mouse drift (+0.0389, region probability 0.449) is a caption
note only, not plotted: it is a different interval type.

Self-containment (Dec 5, 2026): every forest row prints its slope with
its 95 percent interval and its p value as text. The human depth-model
strip includes the plain linear row (linear_log_umi, slope -0.0071,
p 0.61), which the data supports and which is the same model as the
overall human row above it; the earlier art showed the combined linear
plus inverse-square-root row instead and left the plain linear row out.
Panel A names the mature references (18-month mice; human donors aged
30 to 39) and the overall verdicts (mouse undecided, human
non-detection). Panel B1 prints the naive CD4 slopes with intervals
and the 56 percent bias share; panel B2 prints the verdict counts.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Patch

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
sys.path.insert(0, str(REPO / "scripts"))
from figstyle import (BLUE, VERMILION, GREEN, GREY, GOLD, INK, style_ax,
                      forest, save_fig)

LIGHT_GREY = "#CCCCCC"
# Debiased CD4 slope (tex, disorder subsection): Bayesian interval, not a
# frequentist CI; direction probability 0.9997.
DEBIASED = {"slope": 0.000313, "lo": 0.000132, "hi": 0.000492}
# Gene-coordination verdict counts (tex, disorder subsection).
COORD = {
    "gao": {"prove": 0, "not_prove": 6, "inconclusive": 7, "untestable": 0,
            "n": 13},
    "yazar": {"prove": 0, "not_prove": 6, "inconclusive": 10,
              "untestable": 12, "n": 28},
}


def drift_row(d, endpoint="profile_hellinger_centroid_mean"):
    assert len(d) == 1, d
    r = d.iloc[0]
    return {"slope": float(r["slope"]), "lo": float(r["ci95_low"]),
            "hi": float(r["ci95_high"]), "p": float(r["pvalue"]),
            "n": int(r["n_donors"])}


def load_drift():
    m = pd.read_csv(REPO / "results" / "followup-mature-drift-mouse.csv")
    h = pd.read_csv(REPO / "results" / "followup-mature-drift-human.csv")
    ep = "profile_hellinger_centroid_mean"
    out = {}
    mg = m[(m["variant"] == "global") & (m["endpoint"] == ep) &
           (m["tissue"] == "All tested tissues") & (m["depth"] == "full")]
    out["mouse_overall"] = drift_row(
        mg[mg["adjustment"] == "linear_log_umi"])
    out["mouse_overall_unadj"] = drift_row(mg[mg["adjustment"] == "unadjusted"])
    assert abs(out["mouse_overall"]["slope"] - (-0.0137)) < 0.001
    assert abs(out["mouse_overall"]["p"] - 0.816) < 0.01
    mt = m[(m["variant"] == "per_tissue") & (m["endpoint"] == ep) &
           (m["adjustment"] == "linear_log_umi") & (m["depth"] == "full")]
    for tissue, key in [("Lung", "lung"), ("Limb_Muscle", "limb_muscle"),
                        ("Kidney", "kidney"), ("Spleen", "spleen")]:
        out[key] = drift_row(mt[mt["tissue"] == tissue])
    assert abs(out["lung"]["slope"] - (-0.194)) < 0.002
    assert abs(out["limb_muscle"]["slope"] - 0.286) < 0.002
    assert abs(out["kidney"]["slope"] - (-0.231)) < 0.002
    assert abs(out["spleen"]["slope"] - 0.453) < 0.002
    hg = h[(h["variant"] == "global") & (h["endpoint"] == ep) &
           (h["tissue"] == "All tested tissues")]
    out["human_overall"] = drift_row(hg[hg["adjustment"] == "linear_log_umi"])
    assert abs(out["human_overall"]["slope"] - (-0.0071)) < 0.001
    assert abs(out["human_overall"]["p"] - 0.611) < 0.01
    for adj, key in [("unadjusted", "h_unadj"),
                     ("inv_sqrt_umi", "h_inv_sqrt"),
                     ("linear_log_umi", "h_lin"),
                     ("linear_plus_inv_sqrt", "h_lin_inv"),
                     ("quadratic_log_umi", "h_quad"),
                     ("spline_log_umi", "h_spline")]:
        out[key] = drift_row(hg[hg["adjustment"] == adj])
    # The plain linear row is the same model as the overall human row:
    # it must match it exactly, and it is plotted in the depth-model
    # strip as well as in the overall group above it.
    assert out["h_lin"] == out["human_overall"], out["h_lin"]
    assert abs(out["h_inv_sqrt"]["slope"] - 0.0302) < 0.001
    assert abs(out["h_inv_sqrt"]["p"] - 0.049) < 0.005
    return out


def _fmt_p(p):
    return f"p {p:.2g}" if p >= 0.001 else f"p {p:.1e}"


def _slope_label(d):
    """Slope with its 95 percent interval, printed as text on the row."""
    return (f"slope {d['slope']:+.3f} "
            f"[{d['lo']:+.3f}, {d['hi']:+.3f}]")


def load_dispersion():
    d = pd.read_csv(REPO / "results" /
                    "followup-mature-block1-residual-dispersion.csv")
    cd4 = d[d["cell_type"] ==
            "naive thymus-derived CD4-positive, alpha-beta T cell"]
    cd4 = cd4[cd4["dataset"] == "yazar"]
    out = {}
    for arm, key in [("primary", "primary"), ("reweighted", "reweighted"),
                     ("unadjusted", "unadjusted"), ("rarefied", "rarefied")]:
        r = cd4[cd4["arm"] == arm]
        assert len(r) == 1, (arm, len(r))
        r = r.iloc[0]
        out[key] = {"slope": float(r["slope_per_decade"]),
                    "lo": float(r["ci95_low"]), "hi": float(r["ci95_high"]),
                    "p": float(r["pvalue"]), "q": float(r["q_bh"]),
                    "n": int(r["n_donors"])}
    assert abs(out["primary"]["slope"] - 0.000714) < 1e-5
    assert abs(out["primary"]["q"] - 8.28e-07) < 1e-7
    # Per-type verdict counts (pooled row excluded): dispersion bars.
    verdicts = {}
    for ds, n_types in [("gao", 13), ("yazar", 16)]:
        p = d[(d["dataset"] == ds) & (d["arm"] == "primary") &
              (d["status"] == "EVALUATED") & (d["is_pooled"] == False)]
        assert len(p) == n_types, (ds, len(p))
        vc = p["celltype_verdict"].value_counts().to_dict()
        verdicts[ds] = {
            "prove": vc.get("PROVES", 0),
            "not_prove": vc.get("DOES NOT PROVE", 0),
            "inconclusive": vc.get("INCONCLUSIVE", 0),
            "untestable": vc.get("UNTESTABLE", 0),
            "n": n_types,
        }
    assert verdicts["gao"]["prove"] == 0 and verdicts["yazar"]["prove"] == 1
    return out, verdicts


def main():
    dr = load_drift()
    cd4, disp = load_dispersion()

    fig = plt.figure(figsize=(7.2, 9.0))
    gs = GridSpec(2, 1, height_ratios=[11, 5], hspace=0.75, figure=fig)
    fig.suptitle("Whole-profile drift and disorder do not rise in general",
                 fontsize=14, fontweight="bold", y=0.995)

    # --- Panel A: drift forest, three grouped sub-axes ------------------
    # Group 1: overall (mouse + human). Group 2: mouse organs.
    # Group 3: human, by depth model.
    gsA = GridSpecFromSubplotSpec(3, 1, subplot_spec=gs[0, 0],
                                  height_ratios=[2, 4, 6], hspace=0.6)
    axA1 = fig.add_subplot(gsA[0, 0])
    forest(axA1,
           ["Mouse, all tissues (linear depth model)",
            "Human, all tissues (linear depth model)"],
           [dr["mouse_overall"]["slope"], dr["human_overall"]["slope"]],
           [dr["mouse_overall"]["lo"], dr["human_overall"]["lo"]],
           [dr["mouse_overall"]["hi"], dr["human_overall"]["hi"]],
           [GREY, GREY],
           qlabels=[f"{_slope_label(dr['mouse_overall'])}\n"
                    f"{_fmt_p(dr['mouse_overall']['p'])} (n = 14 mice), "
                    "verdict: undecided",
                    f"{_slope_label(dr['human_overall'])}\n"
                    f"{_fmt_p(dr['human_overall']['p'])} (n = 407 donors), "
                    "verdict: non-detection"],
           xlim=(-0.55, 1.05), xlabel="",
           opens=[True, True])
    axA1.set_title("A  Whole-profile drift: no significant slope in either species",
                   loc="left", fontsize=13)
    style_ax(axA1)
    axA1.tick_params(labelbottom=False)
    axA2 = fig.add_subplot(gsA[1, 0])
    organs = [("Mouse lung", dr["lung"]), ("Mouse limb muscle", dr["limb_muscle"]),
              ("Mouse kidney", dr["kidney"]), ("Mouse spleen", dr["spleen"])]
    forest(axA2, [o[0] for o in organs],
           [o[1]["slope"] for o in organs],
           [o[1]["lo"] for o in organs], [o[1]["hi"] for o in organs],
           [(VERMILION if o[1]["slope"] > 0 else BLUE) if o[1]["p"] < 0.05
            else GREY for o in organs],
           qlabels=[f"{_slope_label(o[1])}, {_fmt_p(o[1]['p'])} "
                    f"(n = {o[1]['n']})" for o in organs],
           xlim=(-0.55, 1.05), xlabel="",
           opens=[o[1]["p"] >= 0.05 for o in organs])
    axA2.set_title("Mouse organs (disagree in sign)", loc="left", fontsize=12)
    style_ax(axA2)
    axA2.tick_params(labelbottom=False)
    axA3 = fig.add_subplot(gsA[2, 0])
    models = [("Human, unadjusted", dr["h_unadj"], ""),
              ("Human, inverse-square-root depth", dr["h_inv_sqrt"],
               "  nominally positive"),
              ("Human, linear depth (same as overall row above)",
               dr["h_lin"], ""),
              ("Human, linear + inverse-square-root", dr["h_lin_inv"], ""),
              ("Human, quadratic depth", dr["h_quad"], ""),
              ("Human, spline depth", dr["h_spline"], "")]
    forest(axA3, [m[0] for m in models],
           [m[1]["slope"] for m in models],
           [m[1]["lo"] for m in models], [m[1]["hi"] for m in models],
           [(VERMILION if m[1]["slope"] > 0 else BLUE) if m[1]["p"] < 0.05
            else GREY for m in models],
           qlabels=[f"{_slope_label(m[1])}, {_fmt_p(m[1]['p'])}"
                    f" (n = {m[1]['n']}){m[2]}" for m in models],
           xlim=(-0.55, 1.05),
           xlabel="Whole-profile drift, SD change per tenth of lifespan\n"
                  "(Hellinger distance from a mature reference: 18-month mice; "
                  "human donors aged 30 to 39)",
           opens=[m[1]["p"] >= 0.05 for m in models])
    axA3.set_title("Human, by depth model (all 407 donors)", loc="left",
                   fontsize=12)
    style_ax(axA3)

    # --- Panel B: disorder ----------------------------------------------
    # The two mini-panels are narrow, so the p labels sit just right of
    # the longest error bar (qlabel_x) and the B2 row labels are short;
    # otherwise the labels spill into the neighbouring panel.
    gsB = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs[1, 0],
                                  width_ratios=[5, 6], wspace=0.6)
    # B1: naive CD4 dispersion forest. The debiased row is a Bayesian
    # interval (direction probability 0.9997); the "56 percent is bias"
    # note is in the caption.
    axB1 = fig.add_subplot(gsB[0, 0])
    # Row labels carry the slope and interval on a second line: the
    # panel is too narrow for slope text on the right, where it would
    # run into the B2 row labels. The debiased interval is the 95%
    # equal-tailed Bayesian interval (results file ci_type).
    def _cd4_label(d):
        return (f"+{d['slope']:.5f} "
                f"[{d['lo']:+.5f}, {d['hi']:+.5f}]")
    b1 = [
        ("Primary\n" + _cd4_label(cd4["primary"]), cd4["primary"],
         f"{_fmt_p(cd4['primary']['p'])}, q {cd4['primary']['q']:.2g}"),
        ("Reweighted\n" + _cd4_label(cd4["reweighted"]),
         cd4["reweighted"], _fmt_p(cd4["reweighted"]["p"])),
        ("Debiased (Bayes interval)\n" + _cd4_label(DEBIASED),
         {**DEBIASED, "p": None, "n": 777}, "prob 0.9997"),
        ("Unadjusted\n" + _cd4_label(cd4["unadjusted"]),
         cd4["unadjusted"], _fmt_p(cd4["unadjusted"]["p"])),
        ("Rarefied\n" + _cd4_label(cd4["rarefied"]),
         cd4["rarefied"], _fmt_p(cd4["rarefied"]["p"])),
    ]
    forest(axB1, [r[0] for r in b1],
           [r[1]["slope"] for r in b1],
           [r[1]["lo"] for r in b1], [r[1]["hi"] for r in b1],
           [VERMILION, VERMILION, VERMILION, GREY, GREY],
           qlabels=[r[2] for r in b1],
           xlim=(-0.0007, 0.0016),
           xlabel="Residual dispersion slope per decade (raw units)\n"
                  "56% of the primary slope is finite-cell-count bias "
                  "(66.4% full range)",
           opens=[False, False, False, True, True], qlabel_x=0.00115,
           labelsize=9.5, qsize=9.5)
    axB1.set_title("B1  Naive CD4 T cells, Yazar et al. blood", loc="left",
                   fontsize=12)
    style_ax(axB1)

    # B2: verdict-count stacked bars.
    axB2 = fig.add_subplot(gsB[0, 1])
    bars = [
        ("Dispersion, Gao et al. heart", disp["gao"]),
        ("Dispersion, Yazar et al. blood", disp["yazar"]),
        ("Coordination, Gao et al. heart", COORD["gao"]),
        ("Coordination, Yazar et al. blood", COORD["yazar"]),
    ]
    segs = [("prove", "Supported", GREEN),
            ("not_prove", "Non-detection\n(adequate precision)", GREY),
            ("inconclusive", "Inconclusive", LIGHT_GREY),
            ("untestable", "Untestable", "white")]
    y = np.arange(len(bars) - 1, -1, -1, dtype=float)
    for yi, (lab, v) in zip(y, bars):
        left = 0
        for key, _, col in segs:
            w = v[key]
            if w:
                axB2.barh(yi, w, left=left, height=0.55, color=col,
                          edgecolor=INK if key == "untestable" else "white",
                          linewidth=0.8,
                          hatch="///" if key == "untestable" else None,
                          zorder=2)
                if w >= 2:
                    axB2.text(left + w / 2, yi, str(w), ha="center",
                              va="center", fontsize=10, fontweight="bold",
                              color="white" if key in ("prove", "not_prove")
                              else INK)
                left += w
        axB2.text(v["n"] + 0.6, yi, f"{v['prove']} of {v['n']}",
                  va="center", fontsize=10, fontweight="bold", color=INK)
    axB2.set_yticks(y)
    axB2.set_yticklabels([b[0] for b in bars], fontsize=10)
    axB2.set_xlim(0, 30)
    axB2.set_xlabel("Cell types")
    axB2.set_title("B2  Verdict counts by decision category", loc="left",
                   fontsize=12)
    style_ax(axB2, xgrid=False)
    axB2.xaxis.grid(True, color="#E5E5E5", linewidth=0.7)
    # Legend below the x label: the panel is too narrow for an in-axes
    # legend (it covered the bottom bar).
    axB2.legend(handles=[Patch(facecolor=c, edgecolor="white", label=l)
                         for _, l, c in segs],
                loc="upper center", bbox_to_anchor=(0.5, -0.30), ncol=2,
                frameon=False, fontsize=9.5)
    fig.text(0.5, 0.35,
             "B  Disorder: one passing type (naive CD4 T cells, n = 777 donors);\n"
             "gene coordination is inconclusive in both datasets.",
             ha="center", fontsize=10.5, fontweight="bold", color=INK)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig5_drift")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")


if __name__ == "__main__":
    main()
