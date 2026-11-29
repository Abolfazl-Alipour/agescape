"""Subtissue check for the removed mouse limb-muscle macrophage fraction row.

Re-derives the subtissue numbers in the removal note (report/plos-one/
final-plos-one.tex, Results) using the paper's own fraction method, so the
note's numbers trace to a script plus a result file instead of prose.

Paper method (scripts/run_mature_only_composition.py, copied verbatim):
  - counts: per-donor cell-type counts from the .h5ad obs, cell types kept
    only when present (>0 cells) in at least 6 donors.
  - CLR: counts + 0.5 pseudocount, divide by the donor's adjusted total,
    log, subtract the mean log across cell types (per donor).
  - OLS of macrophage CLR on age + sex (sex = 1.0 male, 0.0 female),
    age-only fallback if the design is rank-deficient.
  - Mature = age 18 months and older. Doublet-predicted cells and
    cell_ontology_class == "unknown" excluded, as in the paper.

Subtissue is the Tabula Muris Senis processing label per mouse (MUSCLE,
Pre-Sort, missing). It is not an anatomical subregion and the fraction
analysis never uses it.

Outputs:
  - results/followup-mature-subtissue-macrophage.csv: one row per mouse
    (macrophage CLR, age, sex, subtissue) for the mature set and for all
    ages.
  - results/followup-mature-subtissue-macrophage-regressions.csv: the
    three OLS fits (replication, without missing-subtissue mice,
    within missing-subtissue mice only).
  - Prints the numbers the removal note needs, with the paper's
    macrophage effect reproduced as a validation check.

Run from the repo root:  python3 scripts/run_subtissue_macrophage.py
Requires: anndata, pandas, numpy, scipy.
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parent.parent
RESULTS = REPO / "results"
AGE_MAP = {"1m": 1.0, "3m": 3.0, "18m": 18.0, "21m": 21.0, "24m": 24.0, "30m": 30.0}
MACROPHAGE = "macrophage"


def clr_table(counts, pseudocount=0.5):
    """Verbatim from scripts/run_mature_only_composition.py::clr_table."""
    adjusted = counts.astype(float) + pseudocount
    proportions = adjusted.div(adjusted.sum(axis=1), axis=0)
    log_proportions = np.log(proportions)
    return log_proportions.sub(log_proportions.mean(axis=1), axis=0)


def count_table(obs, donor_column, cell_column):
    """Verbatim from scripts/run_mature_only_composition.py::count_table."""
    donors = obs[donor_column].astype(str).unique()
    counts = (obs.groupby([donor_column, cell_column], observed=True).size()
              .unstack(fill_value=0).reindex(donors, fill_value=0))
    valid = (counts > 0).sum(axis=0)
    return counts.loc[:, valid >= 6]


def ols(y, X, names):
    """Classical OLS (same estimates and inference as statsmodels OLS).

    Returns dict with params, standard errors, t values, p values and
    residual degrees of freedom, keyed by column name.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    n, k = X.shape
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = n - rank
    sigma2 = float(resid @ resid / df) if df > 0 else float("nan")
    cov = sigma2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    tvals = beta / se
    pvals = 2.0 * stats.t.sf(np.abs(tvals), df)
    return {
        name: {"effect": float(b), "se": float(s), "t": float(t), "p": float(p)}
        for name, b, s, t, p in zip(names, beta, se, tvals, pvals)
    } | {"df_resid": int(df), "n": int(n)}


def fit_slope(frame, label):
    """OLS of macrophage CLR on age + sex for the mice in frame.

    Same fallback as the paper's regress_fractions: if age and sex are
    rank-deficient (in the four non-missing mice all 18-month animals are
    female and all 30-month animals are male, so sex is a linear function
    of age), fit age only.
    """
    X = np.column_stack([
        np.ones(len(frame)),
        frame["age_months"].to_numpy(dtype=float),
        frame["sex_male"].to_numpy(dtype=float),
    ])
    names = ["const", "age", "sex"]
    model = "age_plus_sex"
    if np.linalg.matrix_rank(X) < X.shape[1]:
        X = X[:, :2]
        names = ["const", "age"]
        model = "age_only_rank_deficient_sex"
    out = ols(frame["macrophage_clr"].to_numpy(dtype=float), X, names)
    out["label"] = label
    out["model"] = model
    return out


def main():
    path = REPO / "data" / "interim" / "m1-qc-cleaned-Limb_Muscle.h5ad"
    adata = ad.read_h5ad(path)
    obs = adata.obs.copy()
    print("obs columns:", sorted(obs.columns.tolist()))
    print("cell_ontology_class values with 'macro':",
          sorted(v for v in obs["cell_ontology_class"].astype(str).unique()
                 if "macro" in v.lower()))
    print("subtissue values:", sorted(obs["subtissue"].astype(str).unique()))
    # Subtissue must be constant within a mouse (it is a per-mouse label).
    per_mouse_sub = obs.groupby("mouse.id")["subtissue"].nunique()
    assert (per_mouse_sub == 1).all(), "subtissue varies within a mouse"

    obs = obs[(~obs["predicted_doublet"].astype(bool))
              & (obs["cell_ontology_class"].astype(str) != "unknown")].copy()
    # The h5ad stores missing subtissue as the literal string "nan"
    # (a categorical level); the design CSV stores it as a real NaN.
    # Normalize both to NaN so missing means the same thing everywhere.
    obs["subtissue"] = (obs["subtissue"].astype(str)
                        .replace("nan", np.nan))
    obs["age"] = obs["age"].astype(str).map(AGE_MAP)
    obs["sex"] = (obs["sex"].astype(str).str.lower() == "male").astype(float)
    meta = (obs.groupby("mouse.id")
            .agg(age_months=("age", "first"), sex_male=("sex", "first"),
                 subtissue=("subtissue", "first"))
            .reset_index())
    # Cross-check subtissue against the design CSV (NaN-aware: missing is
    # NaN on both sides after normalization).
    design = pd.read_csv(RESULTS / "m1-animal-tissue-design.csv")
    design = design[design["tissue"] == "Limb_Muscle"][
        ["mouse.id", "subtissue"]].rename(columns={"subtissue": "subtissue_csv"})
    design["subtissue_csv"] = (design["subtissue_csv"].astype(str)
                               .replace("nan", np.nan))
    merged = meta.merge(design, on="mouse.id", how="left")
    same = ((merged["subtissue"].isna() & merged["subtissue_csv"].isna())
            | (merged["subtissue"] == merged["subtissue_csv"]))
    mismatch = merged[~same]
    print("mice in h5ad:", len(meta), "| subtissue mismatches vs design CSV:",
          len(mismatch))
    assert len(mismatch) == 0, "subtissue differs between h5ad and design CSV"

    rows = []
    for label, donor_set in [("mature_18mo_plus", meta[meta["age_months"] >= 18]),
                             ("all_ages", meta)]:
        part = obs[obs["mouse.id"].isin(donor_set["mouse.id"])].copy()
        counts = count_table(part, "mouse.id", "cell_ontology_class")
        clr = clr_table(counts)
        assert MACROPHAGE in clr.columns, "macrophage column missing"
        frame = (donor_set.set_index("mouse.id")
                 .join(clr[MACROPHAGE].rename("macrophage_clr"))
                 .reset_index())
        frame["donor_set"] = label
        rows.append(frame)
        print(f"\n[{label}] donors={len(frame)} "
              f"cell types in CLR table={len(clr.columns)}")
        print(frame.sort_values(["age_months", "subtissue"])
              [["mouse.id", "age_months", "sex_male", "subtissue",
                "macrophage_clr"]].to_string(index=False))

    mature = rows[0]
    all_ages = rows[1]

    # Validation: reproduce the paper's macrophage effect on the mature set.
    rep = fit_slope(mature, "replication_all_mature")
    print("\nVALIDATION replication (mature, age + sex): "
          f"effect={rep['age']['effect']:.6f} (paper: -0.142945), "
          f"p={rep['age']['p']:.6g} (paper: 0.000436), "
          f"n={rep['n']}, df={rep['df_resid']}")

    # 18-month cross-sectional comparison (both in the mature table).
    age18 = mature[mature["age_months"] == 18]
    nan18 = age18[age18["subtissue"].isna()]["macrophage_clr"]
    pre18 = age18[age18["subtissue"] == "Pre-Sort"]["macrophage_clr"]
    print(f"\n18m missing-subtissue CLR mean={nan18.mean():.4f} "
          f"(values {sorted(nan18.round(4).tolist())})")
    print(f"18m Pre-Sort CLR mean={pre18.mean():.4f} "
          f"(values {sorted(pre18.round(4).tolist())})")

    # MUSCLE batch at every age (all-ages table; 30m also in mature table).
    for label, frame in [("all_ages", all_ages), ("mature", mature)]:
        mus = frame[frame["subtissue"] == "MUSCLE"]
        print(f"\nMUSCLE macrophage CLR ({label}):")
        print(mus.groupby("age_months")["macrophage_clr"]
              .agg(["mean", "count"]).round(4).to_string())

    # Slopes on the mature table.
    non_nan = mature[mature["subtissue"].notna()]
    nan_only = mature[mature["subtissue"].isna()]
    wo = fit_slope(non_nan, "without_missing_subtissue")
    wn = fit_slope(nan_only, "within_missing_subtissue_only")
    print(f"\nWithout missing-subtissue mice (mature, n={wo['n']}, "
          f"model={wo['model']}): "
          f"slope={wo['age']['effect']:.6f} per month, "
          f"t={wo['age']['t']:.2f}, p={wo['age']['p']:.4g}, df={wo['df_resid']}")
    print(f"Within missing-subtissue mice only (mature, n={wn['n']}, "
          f"model={wn['model']}): "
          f"slope={wn['age']['effect']:.6f} per month, "
          f"t={wn['age']['t']:.2f}, p={wn['age']['p']:.4g}, df={wn['df_resid']}")

    # Write the result files (one table per file, so each reads cleanly
    # with a plain pd.read_csv).
    per_mouse = pd.concat(rows, ignore_index=True)
    per_mouse = per_mouse[["donor_set", "mouse.id", "age_months", "sex_male",
                           "subtissue", "macrophage_clr"]]
    reg_rows = []
    for r in [rep, wo, wn]:
        reg_rows.append({
            "label": r["label"], "model": r["model"], "n": r["n"],
            "df_resid": r["df_resid"],
            "slope_per_month": r["age"]["effect"], "se": r["age"]["se"],
            "t": r["age"]["t"], "p": r["age"]["p"],
        })
    per_mouse_path = RESULTS / "followup-mature-subtissue-macrophage.csv"
    reg_path = RESULTS / "followup-mature-subtissue-macrophage-regressions.csv"
    per_mouse.to_csv(per_mouse_path, index=False)
    pd.DataFrame(reg_rows).to_csv(reg_path, index=False)
    print(f"\nWrote {per_mouse_path}")
    print(f"Wrote {reg_path}")


if __name__ == "__main__":
    main()
