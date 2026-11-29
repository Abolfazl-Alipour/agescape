#!/usr/bin/env python3
"""
Derive worm developmental and aging signatures for hyperfunction v2,
Arm C (C. elegans, Gao atlas GSE229022).

Units are the atlas tissues (the atlas annotates tissues, and the repo's
worm work uses the tissue column as the cell type). The sample (a pool of
worms, the donor) is the inferential unit, never the cell. Ages come
from orig.ident, as in the repo's Gao worm work
(scripts/run_gao_worm_aging.py): donor N2D1 is day 1, N2D6 day 6, N2D12
day 12, N2D14 day 14; R/R2 suffixes are replicate samples.

Age groups, pre-specified: young day 1, mature day 6, old day 14. Day 12
is excluded as intermediate. Contrasts: developmental day 1 vs day 6,
aging day 6 vs day 14.

Method, same as the mouse template: PyDESeq2, eligibility at least 3
samples and at least 50 cells on both sides per tissue, the floor-10 rule
(at least 3 samples per age each contributing at least 10 cells),
uniform BH (independent_filter=False) with an independent BH
recomputation, FDR below 0.05, absolute log2FC at least 0.25, and the
same clean-gene filters adapted to worm (below). X holds raw counts
(verified: row sums equal nCount_RNA exactly).

Design adaptation, stated here: worms are hermaphrodites, so sex has no
variation and is dropped. Sequencing platform (NextSeq vs other) is
confounded with age (all day-1 samples are non-NextSeq, while day 6, 12,
and 14 mix NextSeq and non-NextSeq), so platform_nextseq is included as
a covariate: design platform_nextseq plus age group when the design
matrix is full rank, otherwise age group only. This is the same
full-rank rule as the mouse template, with platform in place of sex.

Clean-gene filter, worm adaptation: gene biotype from Ensembl WBcel235
release-110 must be protein_coding (data/reference/
worm-ensembl-wbcel235-gene-biotypes.csv, by gene symbol); mitochondrially
encoded genes are removed by symbol (MTCE.* prefix, atp-6, ctb-1,
ctc-1/2/3, nduo-1 to nduo-6), mirroring the mouse mt- rule; ribosomal
genes are removed by symbol (rpl-* and rps-* prefixes), mirroring the
mouse Rpl/Rps rule. If the biotype file is absent, the biotype step is
skipped and the script records clean_filter_biotype as symbol_only.

P0 preserves the original M2 independent-filtering DE rule. P1 preserves
the original uniform-BH, floor-10, clean-gene, tissue-pooling, and
mean-log2FC direction rules.

Model used for this implementation and report: Muse Spark.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "42")

import re
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

DATA_PATH = REPO / "data" / "interim" / "worm-gao-integrated.h5ad"
REF_DIR = REPO / "data" / "reference"
RESULTS = REPO / "results"
RESULTS.mkdir(exist_ok=True)

NORMAL_SAMPLES = {
    "N2D1", "N2D1R", "N2OPD1",
    "N2D6", "N2D6R", "N2D6R2",
    "N2D12", "N2D12R", "N2D12R2",
    "N2D14", "N2D14R", "N2D14R2",
}
NEXTSEQ_SAMPLES = {"N2D6R", "N2D6R2", "N2D12R", "N2D12R2", "N2D14R", "N2D14R2"}
REPRODUCTIVE = {"Germline", "Embroynic_cells", "Sperms"}
CONTRASTS = [
    {"label": "dev", "ref": 1.0, "target": 6.0, "ages": [1.0, 6.0]},
    {"label": "age", "ref": 6.0, "target": 14.0, "ages": [6.0, 14.0]},
]
MT_GENES = {
    "MTCE.4", "MTCE.7", "MTCE.26", "MTCE.33",
    "atp-6", "ctb-1", "ctc-1", "ctc-2", "ctc-3",
    "nduo-1", "nduo-2", "nduo-3", "nduo-4", "nduo-5", "nduo-6",
}
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25
MIN_SAMPLES = 3
MIN_CELLS = 50
FLOOR10_CELLS = 10
MODEL = "Muse Spark"

set_seeds(42)
warnings.filterwarnings("ignore", category=FutureWarning)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def safe_tissue_name(tissue):
    return tissue.replace(" ", "_").replace(",", "").replace("-", "_")


def ineligibility_reason(row, ages):
    reasons = []
    for age in ages:
        n = int(row[f"n_samples_{age:g}"])
        c = int(row[f"n_cells_{age:g}"])
        if n == 0 and c == 0:
            reasons.append(f"no day {age:g} samples or cells")
        else:
            if n < MIN_SAMPLES:
                reasons.append(f"day {age:g} has {n} samples, requires at least {MIN_SAMPLES}")
            if c < MIN_CELLS:
                reasons.append(f"day {age:g} has {c} cells, requires at least {MIN_CELLS}")
    return "; ".join(reasons) if reasons else "eligible"


def load_biotypes():
    path = REF_DIR / "worm-ensembl-wbcel235-gene-biotypes.csv"
    if not path.exists():
        print("WARNING: worm biotype file absent; clean filter is symbol-only", flush=True)
        return {}, "symbol_only"
    frame = pd.read_csv(path)
    return dict(zip(frame["gene_symbol"].astype(str), frame["gene_biotype"].astype(str))), "ensembl_wbcel235"


def load_worm_clean(gene, biotypes, biotype_source):
    gene = str(gene)
    if gene in MT_GENES or gene.startswith("MTCE."):
        return False
    if gene.startswith(("rpl-", "rps-")):
        return False
    if biotype_source == "ensembl_wbcel235":
        if biotypes.get(gene, "unknown") != "protein_coding":
            return False
    return True


def choose_design(metadata, target_level):
    design = "~ platform_nextseq + age_group"
    status = "kept"
    reason = "platform varies and the design columns are full rank"
    if metadata["platform_nextseq"].nunique() < 2:
        design = "~ age_group"
        status = "dropped"
        reason = "platform has no variation"
    else:
        design_matrix = np.column_stack(
            [
                np.ones(len(metadata)),
                metadata["platform_nextseq"].to_numpy(dtype=float),
                (metadata["age_group"].astype(str) == str(target_level)).astype(int),
            ]
        )
        if np.linalg.matrix_rank(design_matrix) < design_matrix.shape[1]:
            design = "~ age_group"
            status = "dropped"
            reason = "platform is collinear with age group"
    return design, status, reason


def independent_uniform_bh(pvalues):
    adjusted = np.full(len(pvalues), np.nan, dtype=float)
    valid = pvalues.notna().to_numpy()
    if valid.any():
        adjusted[valid] = multipletests(
            pvalues.loc[valid].to_numpy(), method="fdr_bh"
        )[1]
    return adjusted


def run_de(counts, metadata, ref_level, target_level, sig_prefix):
    keep_genes = counts.columns[counts.sum(axis=0) >= 10]
    if len(keep_genes) == 0:
        raise ValueError("No genes pass the total-count filter of at least 10")
    sub_counts = counts[keep_genes].astype(int)
    design, platform_status, platform_reason = choose_design(metadata, target_level)
    contrast = ["age_group", str(target_level), str(ref_level)]
    dds = DeseqDataSet(
        counts=sub_counts,
        metadata=metadata,
        design=design,
        refit_cooks=True,
        n_cpus=4,
        quiet=True,
    )
    dds.deseq2()

    stat_p0 = DeseqStats(
        dds, contrast=contrast, independent_filter=True, n_cpus=4, quiet=True,
    )
    stat_p0.summary()
    result = stat_p0.results_df.copy().rename(
        columns={"log2FoldChange": "log2FC", "padj": "FDR"}
    )

    stat_p1 = DeseqStats(
        dds, contrast=contrast, independent_filter=False, n_cpus=4, quiet=True,
    )
    stat_p1.summary()
    uniform_result = stat_p1.results_df.copy()
    if not result.index.equals(uniform_result.index):
        raise AssertionError("P0 and P1 PyDESeq2 result indexes differ")
    if not np.allclose(
        result["log2FC"].to_numpy(),
        uniform_result["log2FoldChange"].to_numpy(),
        equal_nan=True,
    ):
        raise AssertionError("P0 and P1 log2FC values differ")
    if not np.allclose(
        result["pvalue"].to_numpy(), uniform_result["pvalue"].to_numpy(), equal_nan=True
    ):
        raise AssertionError("P0 and P1 raw p-values differ")

    result["FDR_uniform_pydeseq2"] = uniform_result["padj"]
    result["FDR_uniform"] = independent_uniform_bh(result["pvalue"])
    reported = result["FDR_uniform_pydeseq2"]
    recomputed = result["FDR_uniform"]
    if not (reported.isna() == recomputed.isna()).all():
        raise AssertionError("PyDESeq2 and recomputed BH missing-value patterns differ")
    valid = reported.notna()
    max_discrepancy = float(
        np.max(np.abs(reported.loc[valid] - recomputed.loc[valid]))
    ) if valid.any() else 0.0
    result["BH_abs_discrepancy"] = np.abs(reported - recomputed)
    result[f"P0_{sig_prefix}_significant"] = (
        (result["FDR"] < FDR_THRESHOLD)
        & (result["log2FC"].abs() >= FC_THRESHOLD)
    )
    result[f"P1_{sig_prefix}_significant_before_filters"] = (
        (result["FDR_uniform"] < FDR_THRESHOLD)
        & (result["log2FC"].abs() >= FC_THRESHOLD)
    )
    if "lfcSE" in result.columns:
        result["log2FC_ci_low"] = result["log2FC"] - 1.96 * result["lfcSE"]
        result["log2FC_ci_high"] = result["log2FC"] + 1.96 * result["lfcSE"]
    result["design_actual"] = design
    result["platform_term_status"] = platform_status
    result["platform_term_reason"] = platform_reason
    result["age_contrast"] = f"day{target_level:g}_vs_day{ref_level:g}"
    result.index.name = "index"
    diagnostics = {
        "design_actual": design,
        "platform_term_status": platform_status,
        "platform_term_reason": platform_reason,
        "n_tested_genes": len(result),
        "n_bh_pvalues": int(valid.sum()),
        "bh_max_abs_discrepancy": max_discrepancy,
        "bh_pass": bool(max_discrepancy <= 1e-10),
    }
    return result, diagnostics


def standard_obs(adata):
    obs = adata.obs.copy()
    obs["donor"] = obs["orig.ident"].astype(str)
    obs["age_num"] = obs["donor"].str.extract(r"D(\d+)")[0].astype(float)
    obs["platform_nextseq"] = obs["donor"].isin(NEXTSEQ_SAMPLES).astype(float)
    obs["cell_type"] = obs["tissue"].astype(str)
    return obs


def discover_tissues(adata):
    obs = standard_obs(adata)
    obs = obs[
        obs["donor"].isin(NORMAL_SAMPLES) & (obs["singlelet"] == True)  # noqa: E712
    ].copy()
    rows = []
    for tissue, part in obs.groupby("cell_type", observed=True):
        if str(tissue) == "singleton":
            continue
        row = {"tissue": str(tissue)}
        for age in (1.0, 6.0, 12.0, 14.0):
            age_df = part[part["age_num"] == age]
            row[f"n_cells_{age:g}"] = len(age_df)
            row[f"n_samples_{age:g}"] = age_df["donor"].nunique()
            cells_per_sample = age_df.groupby("donor", observed=True).size()
            row[f"samples_ge10_{age:g}"] = int((cells_per_sample >= FLOOR10_CELLS).sum())
        for contrast in CONTRASTS:
            ages = contrast["ages"]
            label = contrast["label"]
            row[f"eligible_{label}"] = "yes" if all(
                row[f"n_samples_{age:g}"] >= MIN_SAMPLES
                and row[f"n_cells_{age:g}"] >= MIN_CELLS
                for age in ages
            ) else "no"
            row[f"ineligibility_reason_{label}"] = ineligibility_reason(row, ages)
            row[f"floor10_eligible_{label}"] = bool(
                row[f"eligible_{label}"] == "yes"
                and all(row[f"samples_ge10_{age:g}"] >= MIN_SAMPLES for age in ages)
            )
        row["eligible_both"] = bool(
            row["eligible_dev"] == "yes" and row["eligible_age"] == "yes"
        )
        row["floor10_both"] = bool(
            row["floor10_eligible_dev"] and row["floor10_eligible_age"]
        )
        rows.append(row)
    eligibility = pd.DataFrame(rows)
    eligibility = eligibility.sort_values(
        ["eligible_both", "n_cells_6", "tissue"], ascending=[False, False, True]
    ).reset_index(drop=True)
    return eligibility, obs


def pseudobulk_tissue(adata, tissue, ages):
    obs = standard_obs(adata)
    mask = (
        obs["donor"].isin(NORMAL_SAMPLES)
        & (obs["singlelet"] == True)  # noqa: E712
        & (obs["cell_type"] == tissue)
        & (obs["age_num"].isin(ages))
    )
    sub = adata[mask.to_numpy()].to_memory()
    sub.obs = standard_obs(sub)
    if sub.obs["donor"].isna().any():
        raise ValueError(f"Missing donor metadata in {tissue}")
    donor_ids = []
    metadata_rows = []
    bulk_rows = []
    for donor, donor_df in sub.obs.groupby("donor", observed=True):
        if donor_df["age_num"].nunique() != 1:
            raise AssertionError(f"Inconsistent donor age in {tissue}")
        cell_idx = np.where((sub.obs["donor"] == donor).to_numpy())[0]
        counts = np.asarray(sub.X[cell_idx].sum(axis=0)).reshape(-1)
        if (counts < 0).any() or not np.allclose(counts, np.rint(counts)):
            raise ValueError(f"Non-count expression values in {tissue}")
        bulk_rows.append(counts)
        donor_ids.append(str(donor))
        metadata_rows.append(
            {
                "donor": str(donor),
                "age_group": str(donor_df["age_num"].iloc[0]),
                "platform_nextseq": float(donor_df["platform_nextseq"].iloc[0]),
            }
        )
    counts_df = pd.DataFrame(bulk_rows, index=donor_ids, columns=sub.var_names)
    metadata = pd.DataFrame(metadata_rows, index=donor_ids)
    metadata["age_group"] = pd.Categorical(
        metadata["age_group"], categories=[str(a) for a in ages]
    )
    if set(metadata["age_group"].astype(str)) != {str(a) for a in ages}:
        raise AssertionError(f"Missing age group in {tissue}")
    return counts_df, metadata, len(sub)


def aggregate_genes(entries, fdr_column, biotypes):
    if not entries:
        return pd.DataFrame(
            columns=[
                "gene_symbol", "direction", "n_tissues_significant",
                "n_tissues_up", "n_tissues_down", "mean_log2FC", "min_FDR",
                "max_abs_log2FC", "tissues_list", "biotype",
            ]
        )
    frame = pd.DataFrame(entries)
    rows = []
    for gene, group in frame.groupby("gene_symbol", sort=True):
        tissues = sorted(group["tissue"].unique())
        mean_lfc = float(group["log2FC"].mean())
        rows.append(
            {
                "gene_symbol": gene,
                "direction": "UP" if mean_lfc > 0 else "DOWN",
                "n_tissues_significant": len(tissues),
                "n_tissues_up": int((group["log2FC"] > 0).sum()),
                "n_tissues_down": int((group["log2FC"] < 0).sum()),
                "mean_log2FC": mean_lfc,
                "min_FDR": float(group[fdr_column].min()),
                "max_abs_log2FC": float(group["log2FC"].abs().max()),
                "tissues_list": ";".join(tissues),
                "biotype": biotypes.get(gene, "unknown"),
            }
        )
    return pd.DataFrame(rows)


def direction_counts(frame):
    if frame.empty:
        return {"total": 0, "up": 0, "down": 0}
    return {
        "total": len(frame),
        "up": int((frame["direction"] == "UP").sum()),
        "down": int((frame["direction"] == "DOWN").sum()),
    }


def main():
    start_time = utc_now()
    start_clock = time.time()
    print(f"Arm C worm derivation started {start_time}", flush=True)
    if not DATA_PATH.exists():
        raise FileNotFoundError(f"Missing worm data: {DATA_PATH}")
    biotypes, biotype_source = load_biotypes()
    print(f"Worm biotype source: {biotype_source} ({len(biotypes)} genes)", flush=True)

    adata = ad.read_h5ad(DATA_PATH, backed="r")
    eligibility, _ = discover_tissues(adata)
    eligibility_path = RESULTS / "followup-hyperfunction-v2-arm-c-worm-eligibility.csv"
    eligibility.to_csv(eligibility_path, index=False)
    eligible = eligibility[eligibility["eligible_both"]].copy()
    print(
        f"Evaluated {len(eligibility)} tissues; {len(eligible)} eligible "
        f"for both contrasts; "
        f"{int(eligibility['floor10_both'].sum())} pass floor-10 in both",
        flush=True,
    )
    if eligible.empty:
        raise RuntimeError("No worm tissue is eligible for both contrasts")

    store = {}
    for contrast in CONTRASTS:
        label = contrast["label"]
        store[label] = {
            "de_results": {},
            "ranking_rows": [],
            "bh_rows": [],
            "p0_entries": [],
            "p1_entries": [],
        }

    for row in eligible.itertuples(index=False):
        tissue = row.tissue
        for contrast in CONTRASTS:
            label = contrast["label"]
            ref_level = contrast["ref"]
            target_level = contrast["target"]
            ages = contrast["ages"]
            sig_prefix = "dev" if label == "dev" else "age"
            tissue_start = time.time()
            counts, metadata, n_cells = pseudobulk_tissue(adata, tissue, ages)
            result, diagnostics = run_de(
                counts, metadata, ref_level, target_level, sig_prefix
            )
            result.insert(0, "tissue", tissue)
            result["gene_biotype"] = [
                biotypes.get(str(g), "unknown") for g in result.index
            ]
            store[label]["de_results"][tissue] = result
            unit_path = (
                RESULTS
                / f"followup-hyperfunction-v2-arm-c-worm-{label}-de_{safe_tissue_name(tissue)}.csv"
            )
            result.to_csv(unit_path)
            n_p0 = int(result[f"P0_{sig_prefix}_significant"].sum())
            n_p1_before = int(result[f"P1_{sig_prefix}_significant_before_filters"].sum())
            store[label]["ranking_rows"].append(
                {
                    "tissue": tissue,
                    "n_samples_total": len(metadata),
                    "n_cells_total": n_cells,
                    f"n_de_p0_{label}": n_p0,
                    "n_de_uniform_before_clean": n_p1_before,
                    f"floor10_eligible_{label}": bool(
                        getattr(row, f"floor10_eligible_{label}")
                    ),
                    **diagnostics,
                    "runtime_s": time.time() - tissue_start,
                }
            )
            store[label]["bh_rows"].append({"tissue": tissue, **diagnostics})
            sig_p0 = result[result[f"P0_{sig_prefix}_significant"]]
            for gene, gene_row in sig_p0.iterrows():
                store[label]["p0_entries"].append(
                    {
                        "tissue": tissue,
                        "gene_symbol": gene,
                        "log2FC": gene_row["log2FC"],
                        "FDR": gene_row["FDR"],
                        "pvalue": gene_row["pvalue"],
                    }
                )
            if getattr(row, f"floor10_eligible_{label}"):
                sig_p1 = result[result[f"P1_{sig_prefix}_significant_before_filters"]]
                for gene, gene_row in sig_p1.iterrows():
                    if load_worm_clean(gene, biotypes, biotype_source):
                        store[label]["p1_entries"].append(
                            {
                                "tissue": tissue,
                                "gene_symbol": gene,
                                "log2FC": gene_row["log2FC"],
                                "FDR_uniform": gene_row["FDR_uniform"],
                                "pvalue": gene_row["pvalue"],
                            }
                        )
            print(
                f"{tissue} {label}: P0 DE={n_p0}, uniform-BH DE before "
                f"clean={n_p1_before}, design={diagnostics['design_actual']}, "
                f"BH max diff={diagnostics['bh_max_abs_discrepancy']:.3g}, "
                f"runtime={time.time() - tissue_start:.1f}s",
                flush=True,
            )
    adata.file.close()

    summary = {
        "model": MODEL,
        "derivation_start_utc": start_time,
        "biotype_source": biotype_source,
        "n_tissues_evaluated": len(eligibility),
        "n_eligible_tissues_both": len(eligible),
        "n_floor10_both": int(eligibility["floor10_both"].sum()),
    }
    for contrast in CONTRASTS:
        label = contrast["label"]
        sig_prefix = "dev" if label == "dev" else "age"
        data = store[label]
        ranking = pd.DataFrame(data["ranking_rows"]).sort_values(
            [f"n_de_p0_{label}", "tissue"], ascending=[False, True]
        )
        ranking.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-worm-{label}-tissue-ranking.csv",
            index=False,
        )
        bh_check = pd.DataFrame(data["bh_rows"])
        bh_check.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-worm-{label}-bh-check.csv",
            index=False,
        )
        p0 = aggregate_genes(data["p0_entries"], "FDR", biotypes)
        p1 = aggregate_genes(data["p1_entries"], "FDR_uniform", biotypes)
        p0.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-worm-{label}-p0-genes.csv",
            index=False,
        )
        p1.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-worm-{label}-p1-genes.csv",
            index=False,
        )
        p0_counts = direction_counts(p0)
        p1_counts = direction_counts(p1)
        max_bh = float(bh_check["bh_max_abs_discrepancy"].max())
        bh_pass = bool(bh_check["bh_pass"].all())
        summary[f"{label}_p0_total"] = p0_counts["total"]
        summary[f"{label}_p0_up"] = p0_counts["up"]
        summary[f"{label}_p0_down"] = p0_counts["down"]
        summary[f"{label}_p1_total"] = p1_counts["total"]
        summary[f"{label}_p1_up"] = p1_counts["up"]
        summary[f"{label}_p1_down"] = p1_counts["down"]
        summary[f"{label}_bh_recomputation_pass"] = bh_pass
        summary[f"{label}_bh_max_abs_discrepancy"] = max_bh
        summary[f"{label}_top_tissue"] = ranking.iloc[0]["tissue"]
        if not bh_pass:
            raise AssertionError(
                f"BH recomputation mismatch ({label}): max difference {max_bh}"
            )

    summary["derivation_end_utc"] = utc_now()
    summary["derivation_duration_s"] = time.time() - start_clock
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-c-worm-summary.csv", index=False
    )
    print(f"Arm C worm derivation finished {summary['derivation_end_utc']}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
