#!/usr/bin/env python3
"""Total-cell refit and leave-one-donor-out (LODO) checks for the two
remaining unverified MSSM fraction rows in Table 4.

Background: after commit f6d6932 (total-cell refit and LODO for the three
MSSM primary fraction rows), Table 4 still carried two MSSM brain rows as
"not verified (total-cell and leave-one-donor-out results have not been
verified for this association)":
- GABAergic neuron (pooled 577 q 0.0294, 399-family fail q 0.057, propeller
  pass q 0.0144)
- sst GABAergic cortical interneuron (pooled 577 q 0.0468, 399-family fail
  q 0.097, propeller pass q 0.0144)

Like the three primary rows, these two were original survivors of the 431
family, so scripts/run_mature_composition_complete.py::secondary_checks
skipped them (it only checks new mature passes).

This script runs exactly the same machinery on these two rows:
- total_cell_fit: CLR OLS on age + log(total recovered eligible cells) + sex
- LODO: primary model (CLR OLS on age + sex) refit leaving out one donor
  at a time (209 fits per row for MSSM)
- BH q for the total-cell refit in the same two families as the
  secondary-checks file: within the MSSM_DLPFC stratum (q_total_bh) and
  over all total-cell fits across all mouse/human strata
  (q_total_refit_family)

Self-checks (fail loudly on mismatch):
1. The recomputed all-strata total-cell frame must reproduce the five
   committed rows of results/followup-mature-composition-secondary-checks.csv
   (total_pvalue, q_total_refit_family, q_total_bh) to 1e-9 relative.
2. The primary model refit must reproduce results/mature-all-species-
   composition.csv effects and p-values for the two rows to 1e-9 relative.

Outputs:
- results/followup-mature-mssm-standing-checks.csv (same columns as the
  secondary-checks file)
- reports/followup-mature-mssm-standing-checks.md
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

import run_mature_composition_complete as rmc  # noqa: E402

RESULTS = REPO / "results"
REPORTS = REPO / "reports"
KEY = ["species", "organ", "cohort", "cell_type"]
TARGETS = [
    ("Human", "brain", "MSSM_DLPFC", "GABAergic neuron"),
    ("Human", "brain", "MSSM_DLPFC", "sst GABAergic cortical interneuron"),
]
TOL = 1e-9


def build_inputs():
    """Filtered (present in >= 6 mature donors) counts + metadata per stratum,
    exactly as collect_tests() builds them."""
    inputs = {}
    for loader in (rmc.mouse_inputs, rmc.human_inputs):
        for species, organ, cohort, all_counts, metadata in loader():
            present = (all_counts > 0).sum(axis=0)
            counts = all_counts.loc[:, present >= 6].copy()
            inputs[(species, organ, cohort)] = (counts, metadata)
    return inputs


def all_total_cell_fits(inputs):
    """Total-cell refit for every cell type in every stratum, exactly as
    secondary_checks() builds the all_total frame."""
    all_total = []
    for key, (counts, metadata) in inputs.items():
        for cell_type in counts.columns:
            result = rmc.total_cell_fit(counts, metadata, cell_type)
            if result is not None:
                all_total.append({"species": key[0], "organ": key[1], "cohort": key[2],
                                  "cell_type": cell_type, **result})
    total = pd.DataFrame(all_total)
    total["q_total_refit_family"] = multipletests(total["total_pvalue"], method="fdr_bh")[1]
    total["q_total_bh"] = np.nan
    for _, indices in total.groupby(["species", "organ", "cohort"]).groups.items():
        total.loc[indices, "q_total_bh"] = multipletests(
            total.loc[indices, "total_pvalue"], method="fdr_bh")[1]
    return total.set_index(KEY)


def check_close(name, got, want):
    if not np.isfinite(got) or not np.isfinite(want):
        raise RuntimeError(f"{name}: non-finite got={got} want={want}")
    rel = abs(got - want) / max(abs(want), 1e-300)
    if rel > TOL:
        raise RuntimeError(f"{name}: got={got} want={want} rel={rel:.3g} > {TOL}")
    return rel


def main():
    inputs = build_inputs()
    print(f"strata: {len(inputs)}", flush=True)

    # --- Self-check 1: reproduce the committed secondary-checks total-cell values
    total = all_total_cell_fits(inputs)
    print(f"total-cell fits in family: {len(total)}", flush=True)
    secondary = pd.read_csv(RESULTS / "followup-mature-composition-secondary-checks.csv")
    worst = 0.0
    for row in secondary.itertuples():
        key = (row.species, row.organ, row.cohort, row.cell_type)
        got = total.loc[key]
        worst = max(worst,
                    check_close(f"{key} total_pvalue", got["total_pvalue"], row.total_pvalue),
                    check_close(f"{key} q_total_refit_family", got["q_total_refit_family"], row.q_total_refit_family),
                    check_close(f"{key} q_total_bh", got["q_total_bh"], row.q_total_bh))
    print(f"self-check 1 passed: 5 committed rows reproduced, worst rel diff {worst:.3g}", flush=True)

    # --- Self-check 2: primary model reproduces the composition CSV for the 2 rows
    composition = pd.read_csv(RESULTS / "mature-all-species-composition.csv")
    comp = composition.set_index(KEY)
    primary = {}
    for key in TARGETS:
        counts, metadata = inputs[key[:3]]
        clr = rmc.clr_table(counts)
        row, reason = rmc.fit_row(clr, counts, metadata, key[3], *key[:3])
        if row is None:
            raise RuntimeError(f"primary fit failed for {key}: {reason}")
        want = comp.loc[key]
        check_close(f"{key} primary effect", row["effect"], want["effect"])
        check_close(f"{key} primary pvalue", row["pvalue"], want["pvalue"])
        primary[key] = row
    print("self-check 2 passed: primary effects/p-values reproduce the composition CSV", flush=True)

    # --- LODO for the two rows (mirror secondary_checks loop)
    propeller = pd.read_csv(RESULTS / "followup-mature-propeller-full-577.csv")
    prop = propeller.set_index(KEY)
    human = pd.read_csv(RESULTS / "followup-mature-composition-human.csv")
    hum = human.set_index(KEY)
    records = []
    for key in TARGETS:
        counts, metadata = inputs[key[:3]]
        clr = rmc.clr_table(counts)
        hit = primary[key]
        lodo = []
        for donor in counts.index:
            keep = counts.index != donor
            lrow, _ = rmc.fit_row(clr.loc[keep], counts.loc[keep], metadata,
                                  key[3], *key[:3])
            if lrow is not None:
                lodo.append({"donor": donor, "effect": lrow["effect"], "pvalue": lrow["pvalue"]})
        lodo_df = pd.DataFrame(lodo)
        if len(lodo_df) != len(counts):
            raise RuntimeError(f"LODO fits {len(lodo_df)} != donors {len(counts)} for {key}")
        changes = (lodo_df["effect"] - hit["effect"]).abs()
        trow = total.loc[key]
        prow = prop.loc[key]
        hrow = hum.loc[key]
        records.append({
            "species": key[0], "organ": key[1], "cohort": key[2], "cell_type": key[3],
            "status": "STANDING_ROW",
            "effect": hit["effect"], "se": hit["se"], "pvalue": hit["pvalue"],
            "q_431_family": hrow["q_431_family"], "q_refit_family": hrow["q_refit_family"],
            "n_donors": hit["n_donors"], "n_present": hit["n_present"],
            "total_effect": trow["total_effect"], "total_se": trow["total_se"],
            "total_ci95_low": trow["total_ci95_low"], "total_ci95_high": trow["total_ci95_high"],
            "total_pvalue": trow["total_pvalue"], "total_n_donors": trow["total_n_donors"],
            "q_total_refit_family": trow["q_total_refit_family"],
            "q_total_bh": trow["q_total_bh"],
            "lodo_n_fits": len(lodo_df),
            "lodo_slope_min": lodo_df["effect"].min(),
            "lodo_slope_max": lodo_df["effect"].max(),
            "lodo_pvalue_max": lodo_df["pvalue"].max(),
            "lodo_same_sign": bool(np.all(np.sign(lodo_df["effect"]) == np.sign(hit["effect"]))),
            "lodo_max_abs_slope_change": changes.max(),
            "lodo_max_change_donor": lodo_df.loc[changes.idxmax(), "donor"],
            "propeller_status": "PASS" if prow["q_propeller_pooled_577"] < 0.05 else "FAIL",
            "propeller_reason": f"propeller q_bh = {prow['q_propeller_pooled_577']:.4g} (p = {prow['propeller_pvalue']:.4g}) full-577 file",
            "propeller_pvalue": prow["propeller_pvalue"],
            "propeller_q_bh": prow["q_propeller_pooled_577"],
            "study_aware_status": "not applicable outside Lung_Integrated",
        })
    out = pd.DataFrame(records)
    out_path = RESULTS / "followup-mature-mssm-standing-checks.csv"
    out.to_csv(out_path, index=False)
    print(f"wrote {out_path}", flush=True)
    for r in out.itertuples():
        print(f"{r.cell_type}: total_effect={r.total_effect:.6g} total_p={r.total_pvalue:.6g} "
              f"q_total_refit={r.q_total_refit_family:.6g} q_total_bh={r.q_total_bh:.6g} "
              f"lodo_n={r.lodo_n_fits} lodo_range=[{r.lodo_slope_min:.6g}, {r.lodo_slope_max:.6g}] "
              f"lodo_pmax={r.lodo_pvalue_max:.6g} same_sign={r.lodo_same_sign} "
              f"max_change={r.lodo_max_abs_slope_change:.6g} ({r.lodo_max_change_donor})", flush=True)

    lines = [
        "# Total-cell refit and LODO for the two remaining MSSM standing fraction rows",
        "",
        "Script: scripts/run_followup_mature_mssm_standing_checks.py. "
        "Method is identical to scripts/run_mature_composition_complete.py "
        "(total_cell_fit, fit_row, clr_table): CLR with 0.5 pseudocount, OLS on "
        "age plus sex for the primary model, total-cell refit adds log total "
        "recovered eligible cells per donor, LODO refits the primary model "
        "leaving out one donor at a time.",
        "",
        "These two rows were original survivors of the 431 family, so the "
        "mature secondary-checks run skipped them (it only checks new mature "
        "passes). Their Table 4 total-cell/LODO cells previously read "
        "\"not verified (total-cell and leave-one-donor-out results have not "
        "been verified for this association)\". The numbers below replace that "
        "wording. Companion run: commit f6d6932 did the same for the three MSSM "
        "primary rows.",
        "",
        "## Self-checks",
        "",
        f"1. Recomputed total-cell fits for all {len(total)} stratum/cell-type "
        "combinations reproduce the five committed rows of "
        "results/followup-mature-composition-secondary-checks.csv "
        f"(total_pvalue, q_total_refit_family, q_total_bh) to 1e-9 relative; "
        f"worst relative difference {worst:.3g}.",
        "2. Primary model refits reproduce results/mature-all-species-"
        "composition.csv effects and p-values for the two rows to 1e-9 relative.",
        "",
        "## Results",
        "",
        "| Cell type | Primary effect (CLR/year) | Primary p | Total-cell effect | Total-cell p | "
        "Total-cell q (refit family) | Total-cell q (MSSM stratum) | LODO fits | LODO slope range | "
        "LODO max p | LODO same sign | LODO max abs change (donor) |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for r in out.itertuples():
        lines.append(
            f"| {r.cell_type} | {r.effect:.6g} | {r.pvalue:.6g} | {r.total_effect:.6g} | "
            f"{r.total_pvalue:.6g} | {r.q_total_refit_family:.6g} | {r.q_total_bh:.6g} | "
            f"{r.lodo_n_fits} | {r.lodo_slope_min:.6g} to {r.lodo_slope_max:.6g} | "
            f"{r.lodo_pvalue_max:.6g} | {r.lodo_same_sign} | {r.lodo_max_abs_slope_change:.6g} "
            f"({r.lodo_max_change_donor}) |")
    lines.extend([
        "",
        "## Verdicts",
        "",
    ])
    for r in out.itertuples():
        total_pass = "pass" if r.q_total_refit_family < 0.05 else "fail"
        lodo_pass = "pass" if r.lodo_same_sign and r.lodo_pvalue_max < 0.05 else "fail"
        lines.append(
            f"- {r.cell_type}: total-cell refit {total_pass} "
            f"(q {r.q_total_refit_family:.4g} refit family, q {r.q_total_bh:.4g} MSSM stratum); "
            f"LODO {lodo_pass} ({r.lodo_n_fits} fits, same sign {r.lodo_same_sign}, "
            f"max p {r.lodo_pvalue_max:.4g}).")
    lines.extend([
        "",
        f"Total-cell refit family size: {len(total)} fits. MSSM_DLPFC stratum family size: "
        f"{int((total.reset_index()['cohort'] == 'MSSM_DLPFC').sum())} fits.",
        "",
    ])
    (REPORTS / "followup-mature-mssm-standing-checks.md").write_text("\n".join(lines), encoding="utf-8")
    print("wrote reports/followup-mature-mssm-standing-checks.md", flush=True)


if __name__ == "__main__":
    main()
