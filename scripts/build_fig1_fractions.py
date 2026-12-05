"""Figure 4: cell-type fractions shift in specific types, mature to old.

Sources (all read from the repo):
  results/mature-all-species-composition.csv
    - scan slope (effect, CLR slope per age_unit), SE, 95 percent CI
      (ci95_low / ci95_high), scan q (q_pooled_mature_bh, 577-test
      joint BH), significant flag (significant_pooled_05)
  results/followup-mature-propeller-full-577.csv
    - propeller q under the same 577-test correction
      (q_propeller_pooled_577) and propeller_pass; joined on
      (species, organ, cohort, cell_type)
  reports/followup-mature-fly-worm-checks.md
    - posterior midgut is female-only in the sex split (male-only slope
      +0.0001, p 0.993, null), so it fails and is excluded here

The mouse limb muscle macrophage row is NOT shown: it was removed as a
subtissue processing-batch artifact by a parallel job (Nov 29, 2026).
It passes the scan (q 0.012) and propeller, so its absence is a removal,
not a check failure; the Results note carries the reason.

Self-containment (Dec 5, 2026): every forest row prints its slope with
its 95 percent interval and its scan q as text. Panel A spells out
CLR (centered log ratio) and notes the 577-test joint correction.
Panel B spells out AFCA (Aging Fly Cell Atlas). The footer states the
577-test family and the 39-pass count, names propeller as a different
test rather than a strict confirmation, and states why the macrophage
row is absent.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "report" / "plos-one" / "figures-v3"
sys.path.insert(0, str(REPO / "scripts"))
from figstyle import (BLUE, VERMILION, GREEN, GREY, GOLD, INK, style_ax,
                      forest, save_fig)

MAMMALIAN = [
    "L6b glutamatergic neuron of the primary motor cortex",
    "oligodendrocyte",
    "oligodendrocyte precursor cell",
]
MAMMALIAN_SHORT = {
    "L6b glutamatergic neuron of the primary motor cortex":
        "L6b glutamatergic neuron",
    "oligodendrocyte": "Oligodendrocyte",
    "oligodendrocyte precursor cell": "Oligodendrocyte precursor cell",
}
FLY_SHORT = {
    "16-cell germline cyst in germarium region 2a and 2b":
        "16-cell germline cyst (germarium 2a/2b)",
    "adult Malpighian tubule principal cell of lower ureter":
        "Malpighian tubule principal cell",
    "adult differentiating enterocyte": "Differentiating enterocyte",
    "adult fat body_body": "Fat body",
    "enteroendocrine cell": "Enteroendocrine cell",
    "escort cell": "Escort cell",
    "follicle stem cell and prefollicle cell":
        "Follicle stem + prefollicle cell",
    "prefollicle cell/stalk follicle cell": "Prefollicle / stalk cell",
    "stalk follicle cell": "Stalk follicle cell",
    "T neuron T3": "T neuron T3",
    "centrifugal neuron C2": "Centrifugal neuron C2",
    "distal medullary amacrine neuron Dm8": "Amacrine neuron Dm8",
    "epithelial cell_head": "Head epithelial cell",
    "neuron 1": "Neuron 1",
    "ocellus retinula cell": "Ocellus retinula cell",
    "olfactory receptor neuron": "Olfactory receptor neuron",
    "photoreceptor cell R7": "Photoreceptor R7",
    "pigment cell": "Pigment cell",
    "skeletal muscle of head": "Head skeletal muscle",
    "transmedullary neuron Tm29": "Transmedullary neuron Tm29",
    "ARSC": "ARSC (age-related stressed cells)",
}
# Rows excluded from the headline after the checks (documented, not hidden).
# The four propeller failures are read from the propeller file itself
# (propeller_pass == False); posterior midgut passes propeller but fails
# the sex split, so it is excluded by name here.
EXCLUDED_BY_NAME = {
    "posterior midgut*": "female-only in sex split, male-only null",
}
B_XLIM = (-0.042, 0.066)
B_XLABEL = "CLR slope per day (log share of cells in the tissue)"


def dir_c(d):
    return VERMILION if d["slope"] > 0 else BLUE


def load():
    comp = pd.read_csv(REPO / "results" / "mature-all-species-composition.csv")
    prop = pd.read_csv(REPO / "results" /
                       "followup-mature-propeller-full-577.csv")
    # Family counts: 577 tests, 39 pass (asserted, so a data change fails
    # loudly instead of silently changing the figure).
    assert len(comp) == 577, f"expected 577 composition rows, got {len(comp)}"
    n_pass = int(comp["significant_pooled_05"].sum())
    assert n_pass == 39, f"expected 39 scan passes, got {n_pass}"
    # Propeller q: the propeller file's 577-wide corrected q.
    prop_key = prop.set_index(["species", "organ", "cohort", "cell_type"])
    prop_info = {}
    for _, r in comp.iterrows():
        key = (r["species"], r["organ"], r["cohort"], r["cell_type"])
        pr = prop_key.loc[key]
        prop_info[key] = {
            "prop_q": float(pr["q_propeller_pooled_577"]),
            "prop_pass": bool(pr["propeller_pass"]),
            "status": str(pr["status"]),
        }
    return comp, prop_info


def row_data(r, prop_info):
    key = (r["species"], r["organ"], r["cohort"], r["cell_type"])
    slope = float(r["effect"])
    lo = float(r["ci95_low"])
    hi = float(r["ci95_high"])
    # The file's CI is authoritative (it uses a t critical value, so for
    # small n it is wider than slope +/- 1.96 * SE). Assert only that the
    # interval is symmetric around the slope.
    assert abs((hi - slope) - (slope - lo)) < 1e-3, (key, lo, slope, hi)
    return {
        "cell_type": r["cell_type"],
        "organ": r["organ"],
        "cohort": r["cohort"],
        "slope": slope,
        "lo": lo,
        "hi": hi,
        "q": float(r["q_pooled_mature_bh"]),
        "prop_q": prop_info[key]["prop_q"],
        "prop_pass": prop_info[key]["prop_pass"],
        "status": prop_info[key]["status"],
        "n": int(r["n_donors"]),
        "age_unit": r["age_unit"],
    }


def forest_group(ax, rows, title, show_xlabel=False, title_pad=6,
                 xlim=None, xlabel=None):
    """One forest group (head, body, or worm) with its own group title.
    The worm ARSC slope (0.2275/day) is far larger than any fly slope,
    so the worm group uses its own wider x scale (noted in its title)."""
    labels = [FLY_SHORT[d["cell_type"]] for d in rows]
    colors = [dir_c(d) for d in rows]
    forest(ax, labels,
           [d["slope"] for d in rows],
           [d["lo"] for d in rows], [d["hi"] for d in rows],
           colors, qlabels=[f"q {d['q']:.2g}, slope {d['slope']:+.3f}/day"
                            for d in rows],
           labelsize=9.0, qsize=8.5,
           xlim=xlim if xlim is not None else B_XLIM,
           xlabel=xlabel if xlabel is not None else
           (B_XLABEL if show_xlabel else ""))
    ax.set_title(title, loc="left", fontsize=12, pad=title_pad)
    style_ax(ax)
    if not show_xlabel:
        ax.tick_params(labelbottom=False)


def main():
    comp, prop_info = load()
    # The absent macrophage row, cited in the footer: verify its q
    # values from the data rather than trusting the hard-coded text.
    macro = comp[(comp["species"] == "Mouse") &
                 (comp["organ"] == "Limb_Muscle") &
                 (comp["cell_type"] == "macrophage")]
    assert len(macro) == 1, macro
    macro = row_data(macro.iloc[0], prop_info)
    assert abs(macro["q"] - 0.0124) < 0.001, macro
    assert abs(macro["prop_q"] - 0.0486) < 0.002, macro
    # --- Panel A: the 3 mammalian (human brain) rows -------------------
    mam = comp[(comp["cohort"] == "MSSM_DLPFC") &
               (comp["cell_type"].isin(MAMMALIAN))].copy()
    assert len(mam) == 3, f"expected 3 MSSM rows, got {len(mam)}"
    mam_rows = [row_data(r, prop_info) for _, r in mam.iterrows()]
    mam_rows.sort(key=lambda d: MAMMALIAN.index(d["cell_type"]))
    for d in mam_rows:
        assert d["age_unit"] == "year", d
        assert d["q"] < 0.05 and d["prop_q"] < 0.05 and d["prop_pass"], d
    # Sanity check on the L6b CI against the reported values.
    l6b = mam_rows[0]
    assert abs(l6b["lo"] - 0.01014) < 0.001, l6b
    assert abs(l6b["hi"] - 0.02939) < 0.001, l6b

    # --- Panel B: the 20 clean fly rows + the worm ARSC row -----------
    passes = comp[(comp["significant_pooled_05"] == True) &
                  (comp["species"].isin(["Fruit fly", "C. elegans"]))].copy()
    assert len(passes) == 26, f"expected 26 fly+worm passes, got {len(passes)}"
    fly_rows, worm_rows = [], []
    for _, r in passes.iterrows():
        d = row_data(r, prop_info)
        if not d["prop_pass"]:
            print(f"excluded headline candidate: {d['cell_type']} "
                  f"(propeller q {d['prop_q']:.3g}, fails)")
            continue
        if d["cell_type"] in EXCLUDED_BY_NAME:
            print(f"excluded headline candidate: {d['cell_type']} "
                  f"({EXCLUDED_BY_NAME[d['cell_type']]})")
            continue
        if d["cell_type"] == "ARSC":
            worm_rows.append(d)
        else:
            fly_rows.append(d)
    assert len(fly_rows) == 20, f"expected 20 clean fly rows, got {len(fly_rows)}"
    assert len(worm_rows) == 1, f"expected 1 worm row, got {len(worm_rows)}"
    for d in fly_rows + worm_rows:
        assert d["cell_type"] in FLY_SHORT, f"no short label for {d['cell_type']}"
        assert d["age_unit"] == "day", d
        assert d["prop_q"] < 0.05 and d["prop_pass"], d
    head = sorted([d for d in fly_rows if d["organ"] == "head"],
                  key=lambda d: -d["slope"])
    body = sorted([d for d in fly_rows if d["organ"] == "body"],
                  key=lambda d: -d["slope"])
    assert len(head) == 11 and len(body) == 9, (len(head), len(body))

    all_rows = mam_rows + head + body + worm_rows
    assert len(all_rows) == 24, f"expected 24 headline rows, got {len(all_rows)}"

    # --- Build the figure ----------------------------------------------
    fig = plt.figure(figsize=(7.2, 13.0))
    gs = GridSpec(3, 1, height_ratios=[3, 22, 23], hspace=0.3, figure=fig)
    fig.suptitle("Cell-type fractions shift in a few specific types",
                 fontsize=14, fontweight="bold", y=0.995)

    # Panel A: mammalian forest (per year).
    axA = fig.add_subplot(gs[0, 0])
    labels = [MAMMALIAN_SHORT[d["cell_type"]] for d in mam_rows]
    forest(axA, labels,
           [d["slope"] for d in mam_rows],
           [d["lo"] for d in mam_rows], [d["hi"] for d in mam_rows],
           [dir_c(d) for d in mam_rows],
           qlabels=[f"slope {d['slope']:+.3f} "
                    f"(95% CI {d['lo']:+.3f} to {d['hi']:+.3f}), "
                    f"q {d['q']:.2g}" for d in mam_rows],
           labelsize=10.0, qsize=9.0,
           xlim=(-0.022, 0.038),
           xlabel="Centered log-ratio (CLR) slope per year "
                  "(log share of cells in the organ)\n"
                  "q from one joint correction across 577 fractions")
    axA.set_title("A  Human brain, Mount Sinai School of Medicine (MSSM), "
                  "209 donors",
                  loc="left", fontsize=13)
    style_ax(axA)

    # Panel B: fly + worm, three grouped sub-axes sharing the x scale.
    gsB = GridSpecFromSubplotSpec(3, 1, subplot_spec=gs[1, 0],
                                  height_ratios=[11, 9, 1], hspace=0.25)
    axBh = fig.add_subplot(gsB[0, 0])
    forest_group(axBh, head, "B  Fruit fly head, Aging Fly Cell Atlas "
                 "(AFCA), 36 pools (11 rows)")
    axBb = fig.add_subplot(gsB[1, 0])
    forest_group(axBb, body, "Fly body, 36 pools (9 rows)")
    axBw = fig.add_subplot(gsB[2, 0])
    forest_group(axBw, worm_rows,
                 "Worm (whole animal), 9 pools (1 row), note the wider scale",
                 show_xlabel=True, xlim=(-0.05, 0.36),
                 xlabel="CLR slope per day (log share of cells in the tissue)")

    # Panel C: propeller comparison, -log10(propeller q).
    axC = fig.add_subplot(gs[2, 0])
    vals = [-np.log10(d["prop_q"]) for d in all_rows]
    labels = ([MAMMALIAN_SHORT[d["cell_type"]] for d in mam_rows] +
              [FLY_SHORT[d["cell_type"]] for d in head + body + worm_rows])
    y = np.arange(len(labels) - 1, -1, -1, dtype=float)
    axC.plot(vals, y, "o", color=GREEN, markersize=6,
             markeredgecolor="white", markeredgewidth=0.7, zorder=3)
    axC.axvline(-np.log10(0.05), color=GOLD, linewidth=1.2,
                linestyle="--", zorder=1)
    axC.text(-np.log10(0.05), len(labels) - 0.2, "q = 0.05",
             fontsize=9.5, color=GOLD, ha="left", va="bottom")
    axC.set_yticks(y)
    axC.set_yticklabels(labels, fontsize=10)
    axC.set_xlabel("Propeller comparison: -log10(propeller q), "
                   "577-test correction (right of the line = passes)")
    axC.set_xlim(0, 7.5)
    axC.set_title("C  Propeller, a second method: directional agreement "
                  "on all 24 rows",
                  loc="left", fontsize=13)
    style_ax(axC)
    for yi, d in zip(y, all_rows):
        axC.text(7.5, yi, f"q {d['prop_q']:.2g}", va="center", ha="left",
                 fontsize=9, color=INK)
    fig.text(0.5, 0.01,
             "577 fractions tested (114 mouse, 285 human, 162 fly, 16 worm); "
             "39 pass correction. All 24 headline rows show directional agreement under propeller,\n"
             "an alternative compositional model. Propeller tests the own-share logit slope, a different test of the\n"
             "same question rather than a strict confirmation of the scan.\n"
             "Not shown: mouse limb-muscle macrophage row, removed as a processing-batch artifact (scan q 0.012,\n"
             "propeller q 0.049; it passed the checks, so its absence is a removal, not a failure).",
             ha="center", fontsize=9.5, color=GREY)

    OUT.mkdir(parents=True, exist_ok=True)
    pdf, png = save_fig(fig, OUT, "fig4_fractions")
    print(f"wrote {pdf}  {pdf.stat().st_size} bytes")
    print(f"wrote {png}  {png.stat().st_size} bytes")
    print("headline rows: 3 mammalian + 20 fly + 1 worm = 24")


if __name__ == "__main__":
    main()
