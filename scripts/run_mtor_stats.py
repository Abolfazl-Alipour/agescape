#!/usr/bin/env python3
"""Statistics and verdicts for the mTOR trajectory test (Phase 2).

Reads the per-arm score tables (results/mtor-scores-*.csv) and writes
results/mtor-verdicts.csv (one row per unit for the primary score, plus
sensitivity rows) and results/mtor-stats-all.csv (every score column).

Verdict rules, per unit, on the primary non-cell-cycle score:
  rising:    old above young AND old above mature (both contrasts positive)
  flat:      old about equal to young (neither rising nor declining)
  declining: old significantly BELOW young (old-vs-young difference below
             zero with Benjamini-Hochberg q below 0.05 within the cohort
             family). This is the falsifying outcome for that cell type.
A decline from mature to old alone does NOT falsify: it falsifies only
if old falls below young. BH correction is within each (cohort, score)
family. Donor is the unit. Fly has no young bin, so its verdicts are
mature-to-old only (70 vs 30 days) and cannot falsify cleanly.

Usage: python -m scripts.run_mtor_stats
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from scripts import mtor_scoring as ms

RESULTS = ms.RESULTS

PRIMARY_SCORE = {
    "gao": "score_mtorc1_noncc",
    "yazar": "score_mtorc1_noncc",
    "psychad": "score_mtorc1_noncc",
    "hbcc": "score_mtorc1_noncc",
    "mssm": "score_mtorc1_noncc",
    "tms": "score_mtorc1_noncc",
    "worm": "score_mtorc1_noncc_primary",
    "fly": "score_mtorc1_noncc_primary",
}

YAZAR_PRIMARY_TYPES = {
    "naive thymus-derived CD4-positive, alpha-beta T cell",
    "naive thymus-derived CD8-positive, alpha-beta T cell",
    "central memory CD4-positive, alpha-beta T cell",
    "effector memory CD4-positive, alpha-beta T cell",
    "central memory CD8-positive, alpha-beta T cell",
    "effector memory CD8-positive, alpha-beta T cell",
    "CD4-positive, alpha-beta cytotoxic T cell",
    "gamma-delta T cell",
    "mucosal associated invariant T cell",
    "regulatory T cell",
    "naive B cell",
    "memory B cell",
    "transitional stage B cell",
    "CD14-positive monocyte",
    "CD14-low, CD16-positive monocyte",
    "natural killer cell",
    "CD16-negative, CD56-bright natural killer cell, human",
}

PSYCHAD_PRIMARY_TYPES = {
    "EN_L2_3_IT", "EN_L5_6_NP", "EN_L5_ET", "EN_L6B", "EN_L6_CT", "EN_L6_IT_1", "EN_L6_IT_2",
    "IN_VIP", "IN_SST", "IN_PVALB", "IN_PVALB_CHC", "IN_LAMP5_LHX6", "IN_LAMP5_RELN",
    "Astro", "Oligo", "OPC", "Micro",
}

WORM_HEADLINE = {"Neuron", "Muscle", "Pharynx"}


def tier_for(arm: str, cell_type: str, n_per_bin: dict[str, int]) -> str:
    meets_floor = all(n_per_bin.get(b, 0) >= 6 for b in ("young", "mature", "old"))
    if arm == "gao":
        if cell_type == "Cardiomyocyte":
            return "PRIMARY"
        return "SECONDARY" if meets_floor else "EXPLORATORY"
    if arm == "yazar":
        if cell_type in YAZAR_PRIMARY_TYPES:
            return "PRIMARY"
        return "SECONDARY" if meets_floor else "EXPLORATORY"
    if arm == "psychad":
        if cell_type in PSYCHAD_PRIMARY_TYPES:
            return "PRIMARY"
        return "SECONDARY"
    if arm in ("hbcc", "mssm"):
        return "SECONDARY"
    if arm == "fly":
        return "SECONDARY"
    return "EXPLORATORY"


def fit_unit(sub: pd.DataFrame, score_col: str, bins: list[str], ref_bin: str,
             adjust_sex: bool) -> dict | None:
    """OLS with bin dummies plus optional sex; returns contrasts and slope."""
    sub = sub[sub["age_bin"].isin(bins)].copy()
    if sub["age_bin"].nunique() < 2 or len(sub) < 4:
        return None
    dummies = pd.get_dummies(sub["age_bin"], prefix="", prefix_sep="")
    for b in bins:
        if b not in dummies:
            dummies[b] = 0.0
    dummies = dummies[bins]
    cols = [np.ones(len(sub))]
    names = ["intercept"]
    for b in bins[1:]:
        cols.append(dummies[b].to_numpy(float))
        names.append(f"bin_{b}")
    sex_used = False
    if adjust_sex and "sex" in sub:
        male = (sub["sex"].astype(str).str.lower() == "male").astype(float).to_numpy()
        if len(np.unique(male)) > 1:
            cols.append(male)
            names.append("sex_male")
            sex_used = True
    X = np.column_stack(cols)
    if np.linalg.matrix_rank(X) < X.shape[1] or len(sub) <= X.shape[1]:
        return None
    y = sub[score_col].to_numpy(float)
    fit = ms.ols_all(y, X)
    beta, se, p, cov = fit["beta"], fit["se"], fit["p"], fit["cov"]
    idx = {name: i for i, name in enumerate(names)}
    out: dict[str, float] = {"n": len(sub), "sex_adjusted": float(sex_used)}
    for b in bins[1:]:
        out[f"diff_{b}_vs_{ref_bin}"] = float(beta[idx[f"bin_{b}"]])
        out[f"se_{b}_vs_{ref_bin}"] = float(se[idx[f"bin_{b}"]])
        out[f"p_{b}_vs_{ref_bin}"] = float(p[idx[f"bin_{b}"]])
    if len(bins) == 3:
        last, mid = bins[2], bins[1]
        diff = beta[idx[f"bin_{last}"]] - beta[idx[f"bin_{mid}"]]
        var = cov[idx[f"bin_{last}"]][idx[f"bin_{last}"]] + cov[idx[f"bin_{mid}"]][idx[f"bin_{mid}"]] - 2 * cov[idx[f"bin_{last}"]][idx[f"bin_{mid}"]]
        se_dm = float(np.sqrt(max(var, 0.0)))
        from scipy import stats as _stats

        tstat = diff / se_dm if se_dm > 0 else 0.0
        p_dm = float(2 * _stats.t.sf(abs(tstat), max(fit["dof"], 1)))
        out[f"diff_{last}_vs_{mid}"] = float(diff)
        out[f"se_{last}_vs_{mid}"] = se_dm
        out[f"p_{last}_vs_{mid}"] = p_dm
    age = sub["age"].to_numpy(float)
    cols_slope = [np.ones(len(sub)), age]
    if sex_used:
        cols_slope.append((sub["sex"].astype(str).str.lower() == "male").astype(float).to_numpy())
    X2 = np.column_stack(cols_slope)
    if np.linalg.matrix_rank(X2) == X2.shape[1] and age.std() > 0:
        fit2 = ms.ols_all(y, X2)
        out["slope_per_year"] = float(fit2["beta"][1])
        out["slope_se"] = float(fit2["se"][1])
        out["slope_p"] = float(fit2["p"][1])
    return out


def verdict_from(d_oy: float, d_om: float, q_oy: float) -> tuple[str, str]:
    if d_oy < 0 and q_oy < 0.05:
        return "declining", "old significantly below young (q < 0.05); falsifies hyperfunction for this cell type"
    if d_oy > 0 and d_om > 0:
        if q_oy < 0.05:
            return "rising", "old above young and above mature, old-vs-young q < 0.05; strong support"
        return "rising", "old above young and above mature, old-vs-young not significant; rising trend"
    return "flat", "old about equal to young; program stayed at growth levels"


def summarize_unit(frame: pd.DataFrame, arm: str, score_col: str, sensitivity: str,
                   bins: list[str], ref_bin: str, adjust_sex: bool) -> dict | None:
    sub = frame.copy()
    n_per_bin = {b: int((sub["age_bin"] == b).sum()) for b in bins}
    cells_per_bin = {}
    for b in bins:
        vals = sub.loc[sub["age_bin"] == b, "n_cells"] if "n_cells" in sub else pd.Series([], dtype=float)
        cells_per_bin[b] = int(vals.sum()) if vals.notna().any() else np.nan
    mean_per_bin = {
        b: (float(sub.loc[sub["age_bin"] == b, score_col].mean()) if n_per_bin[b] else float("nan"))
        for b in bins
    }
    sd_per_bin = {
        b: (float(sub.loc[sub["age_bin"] == b, score_col].std(ddof=1)) if n_per_bin[b] > 1 else float("nan"))
        for b in bins
    }
    fit = fit_unit(sub, score_col, bins, ref_bin, adjust_sex)
    row = {
        "arm": arm,
        "cohort": sub["cohort"].iloc[0],
        "cell_type": sub["cell_type"].iloc[0],
        "score_set": score_col,
        "sensitivity": sensitivity,
        "tier": tier_for(arm, sub["cell_type"].iloc[0], n_per_bin),
        "age_unit": sub["age_unit"].iloc[0],
        "n_young": n_per_bin.get("young", 0) if "young" in bins else n_per_bin.get(bins[0], 0),
        "n_mature": n_per_bin.get("mature", 0) if "mature" in bins else n_per_bin.get(bins[1], 0),
        "n_old": n_per_bin.get("old", 0) if "old" in bins else n_per_bin.get(bins[2], 0),
        "cells_young": cells_per_bin.get("young", -1) if "young" in bins else cells_per_bin.get(bins[0], -1),
        "cells_mature": cells_per_bin.get("mature", -1) if "mature" in bins else cells_per_bin.get(bins[1], -1),
        "cells_old": cells_per_bin.get("old", -1) if "old" in bins else cells_per_bin.get(bins[2], -1),
        "mean_young": mean_per_bin.get("young", float("nan")) if "young" in bins else mean_per_bin.get(bins[0], float("nan")),
        "mean_mature": mean_per_bin.get("mature", float("nan")) if "mature" in bins else mean_per_bin.get(bins[1], float("nan")),
        "mean_old": mean_per_bin.get("old", float("nan")) if "old" in bins else mean_per_bin.get(bins[2], float("nan")),
        "sd_young": sd_per_bin.get("young", float("nan")) if "young" in bins else sd_per_bin.get(bins[0], float("nan")),
        "sd_mature": sd_per_bin.get("mature", float("nan")) if "mature" in bins else sd_per_bin.get(bins[1], float("nan")),
        "sd_old": sd_per_bin.get("old", float("nan")) if "old" in bins else sd_per_bin.get(bins[2], float("nan")),
    }
    if fit is None:
        row.update({"status": "UNTESTABLE", "reason": "too few donors for OLS"})
        return row
    row["status"] = "TESTED"
    for key in ("diff_mature_vs_young", "se_mature_vs_young", "p_mature_vs_young",
                "diff_old_vs_young", "se_old_vs_young", "p_old_vs_young",
                "diff_old_vs_mature", "se_old_vs_mature", "p_old_vs_mature",
                "slope_per_year", "slope_se", "slope_p", "sex_adjusted"):
        row[key] = fit.get(key, np.nan)
    # Fly bins are mature30/mature50/old70: rename contrasts to the common names.
    if arm == "fly":
        row["diff_mature_vs_young"] = fit.get("diff_mature50_vs_mature30", np.nan)
        row["se_mature_vs_young"] = fit.get("se_mature50_vs_mature30", np.nan)
        row["p_mature_vs_young"] = fit.get("p_mature50_vs_mature30", np.nan)
        row["diff_old_vs_young"] = fit.get("diff_old70_vs_mature30", np.nan)
        row["se_old_vs_young"] = fit.get("se_old70_vs_mature30", np.nan)
        row["p_old_vs_young"] = fit.get("p_old70_vs_mature30", np.nan)
        row["diff_old_vs_mature"] = fit.get("diff_old70_vs_mature50", np.nan)
        row["se_old_vs_mature"] = fit.get("se_old70_vs_mature50", np.nan)
        row["p_old_vs_mature"] = fit.get("p_old70_vs_mature50", np.nan)
        row["n_young"] = n_per_bin.get("mature30", 0)
        row["n_mature"] = n_per_bin.get("mature50", 0)
        row["n_old"] = n_per_bin.get("old70", 0)
        row["cells_young"] = cells_per_bin.get("mature30", -1)
        row["cells_mature"] = cells_per_bin.get("mature50", -1)
        row["cells_old"] = cells_per_bin.get("old70", -1)
        row["mean_young"] = mean_per_bin.get("mature30", float("nan"))
        row["mean_mature"] = mean_per_bin.get("mature50", float("nan"))
        row["mean_old"] = mean_per_bin.get("old70", float("nan"))
        row["sd_young"] = sd_per_bin.get("mature30", float("nan"))
        row["sd_mature"] = sd_per_bin.get("mature50", float("nan"))
        row["sd_old"] = sd_per_bin.get("old70", float("nan"))
    return row


def main() -> int:
    all_rows: list[dict] = []
    verdict_rows: list[dict] = []
    for arm, primary in PRIMARY_SCORE.items():
        path = RESULTS / f"mtor-scores-{arm}.csv"
        if not path.exists():
            print(f"[{arm}] MISSING {path}, skipped", flush=True)
            continue
        frame = pd.read_csv(path)
        score_cols = [c for c in frame.columns if c.startswith("score_")]
        if arm == "fly":
            bins = ["mature30", "mature50", "old70"]
        else:
            bins = ["young", "mature", "old"]
        ref_bin = bins[0]
        adjust_sex = arm in ("gao", "yazar", "psychad", "hbcc", "mssm", "fly")
        variants: list[tuple[str, pd.DataFrame, list[str]]] = [("primary", frame, score_cols)]
        if arm == "psychad":
            variants.append(("all_donor", frame, score_cols))
        if arm == "gao":
            noenc = frame[frame["study"].astype(str) != "ENCODE v4 (Snyder)"].copy()
            variants.append(("no_encode", noenc, score_cols))
        for sensitivity, sub_frame, cols in variants:
            use = sub_frame
            if arm == "psychad" and sensitivity == "primary":
                use = sub_frame[sub_frame["control"] == 1].copy()
                use = use[use["present"] == True].copy()  # noqa: E712
            elif arm == "psychad":
                use = use[use["present"] == True].copy()  # noqa: E712
            for (cohort_name, cell_type), sub in use.groupby(["cohort", "cell_type"]):
                for score_col in cols:
                    row = summarize_unit(sub, arm, score_col, sensitivity, bins, ref_bin, adjust_sex)
                    if row is None:
                        continue
                    row["n_donors_total"] = int(len(sub))
                    all_rows.append(row)
                    if score_col == primary and sensitivity in ("primary", "all_donor", "no_encode"):
                        verdict_rows.append(row)
            # Sensitivity score columns (mouse 200-gene, fly/worm all-matches).
            sens_map = {"tms": "score_mtorc1_noncc_200gene",
                        "fly": "score_mtorc1_noncc_sens_all",
                        "worm": "score_mtorc1_noncc_sens_all"}
            if arm in sens_map and sensitivity == "primary":
                scol = sens_map[arm]
                label = {"tms": "mouse_200gene", "fly": "all_matches", "worm": "all_matches"}[arm]
                for (cohort_name, cell_type), sub in use.groupby(["cohort", "cell_type"]):
                    row = summarize_unit(sub, arm, scol, label, bins, ref_bin, adjust_sex)
                    if row is None:
                        continue
                    row["n_donors_total"] = int(len(sub))
                    all_rows.append(row)
                    verdict_rows.append(row)
    stats = pd.DataFrame(all_rows)
    verdicts = pd.DataFrame(verdict_rows)
    # BH within each (cohort, score_set, sensitivity) family on old-vs-young p.
    for frame_name, df in (("stats", stats), ("verdicts", verdicts)):
        df["q_old_vs_young"] = np.nan
        for _, idx in df.groupby(["cohort", "score_set", "sensitivity"]).groups.items():
            sub = df.loc[list(idx)]
            mask = sub["status"] == "TESTED"
            if mask.sum() >= 2:
                _, q, _, _ = multipletests(sub.loc[mask, "p_old_vs_young"].to_numpy(float), method="fdr_bh")
                df.loc[sub.index[mask], "q_old_vs_young"] = q
            elif mask.sum() == 1:
                df.loc[sub.index[mask], "q_old_vs_young"] = sub.loc[mask, "p_old_vs_young"]
    sens_primary = {"tms": "score_mtorc1_noncc_200gene",
                    "fly": "score_mtorc1_noncc_sens_all",
                    "worm": "score_mtorc1_noncc_sens_all"}
    for df in (stats, verdicts):
        df["verdict"] = ""
        df["verdict_detail"] = ""
        eligible = df.apply(
            lambda r: r["score_set"] == PRIMARY_SCORE.get(r["arm"], "")
            or r["score_set"] == sens_primary.get(r["arm"], ""), axis=1)
        tested = (df["status"] == "TESTED") & eligible
        for i in df.index[tested]:
            v, detail = verdict_from(float(df.at[i, "diff_old_vs_young"]), float(df.at[i, "diff_old_vs_mature"]),
                                     float(df.at[i, "q_old_vs_young"]))
            df.at[i, "verdict"] = v
            df.at[i, "verdict_detail"] = detail
    stats = stats.sort_values(["arm", "cell_type", "sensitivity", "score_set"]).reset_index(drop=True)
    verdicts = verdicts.sort_values(["arm", "cell_type", "sensitivity"]).reset_index(drop=True)
    stats.to_csv(RESULTS / "mtor-stats-all.csv", index=False)
    verdicts.to_csv(RESULTS / "mtor-verdicts.csv", index=False)
    print(f"wrote {RESULTS / 'mtor-stats-all.csv'} ({len(stats)} rows)", flush=True)
    print(f"wrote {RESULTS / 'mtor-verdicts.csv'} ({len(verdicts)} rows)", flush=True)
    print("\nPrimary verdict counts by arm:", flush=True)
    prim = verdicts[(verdicts["sensitivity"] == "primary")]
    print(prim.groupby(["arm", "verdict"]).size().to_string(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
