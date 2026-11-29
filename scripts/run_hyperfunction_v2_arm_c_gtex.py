#!/usr/bin/env python3
"""
Derive human developmental and aging signatures for hyperfunction v2,
Arm C (GTEx v8 bulk RNA-seq).

Units are GTEx bulk tissues. The donor is the inferential unit, never
the cell (bulk has no cells). Donor age groups, pre-specified: young 20
to 29 years, mature 40 to 49 plus 50 to 59 years, old 70 to 79 years.
Donors aged 30 to 39 and 60 to 69 are excluded as intermediate bins.
Contrasts: developmental young vs mature, aging mature vs old.

Tissues: the repo's established GTEx Track 2 primary tissue subset
(scripts/run_followup_gtex_v8.py): Whole Blood, Muscle - Skeletal,
Lung, Kidney - Cortex, Ovary, Testis. Eligibility is re-derived here
per tissue; Kidney - Cortex does not qualify (only 1 young donor), so
5 tissues are derived. The other 32 tissues that meet the donor rule
were not run in this pass (compute: 74 PyDESeq2 fits on up to about 800
samples each); they are listed in the feasibility file and remain a
follow-up, not a silent exclusion.

Counts come from the repo's verified GTEx v8 gene-reads memmap
(data/tmp_organs/gtex_v8/counts_i32.mmap, built by
scripts/run_followup_gtex_v8.py from the official GCT file). Duplicate
gene symbols are collapsed by summing counts, as in the repo's
prepare_counts_matrix, so the gene key is the symbol throughout.

Method, same as the mouse template: PyDESeq2, design sex plus age
group, eligibility at least 3 donors per age group, uniform BH
(independent_filter=False) with an independent BH recomputation, FDR
below 0.05, absolute log2FC at least 0.25, and the same clean-gene
filters adapted to human (below). The cell-based rules of the
single-cell template (at least 50 cells per age, floor-10 cells per
donor) have no bulk analogue and do not apply; the donor rule (at least
3 donors per age group) is the eligibility rule here. The total-count
filter (at least 10 counts summed across samples) applies per gene as
in the template.

Clean-gene filter, human adaptation: gene biotype from GENCODE v26
(data/reference/human-gencode-v26-gene-biotypes.csv) must be
protein_coding; gene symbols starting with RPL, RPS, or MT-
(ribosomal and mitochondrial) are removed, mirroring the mouse
Rpl/Rps/mt- rule; genes with an empty symbol are removed. There is no
mouse Gm/Rik rule for human.

Fits run in parallel (3 workers, 4 CPUs each for PyDESeq2).

P0 preserves the original M2 independent-filtering DE rule. P1 preserves
the original uniform-BH, clean-gene, tissue-pooling, and mean-log2FC
direction rules. There is no floor-10 step for bulk (see above).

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

import json
import re
import sys
import time
import warnings
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

DATA_ROOT = Path("/home/reza/projects/agescape-revision-data")
GTEX_WORK = DATA_ROOT / "tmp_organs" / "gtex_v8"
GTEX_META = DATA_ROOT / "gtex-metadata"
RESULTS = REPO / "results"
RESULTS.mkdir(exist_ok=True)
REF_DIR = REPO / "data" / "reference"

TRACK2_TISSUES = [
    "Whole Blood",
    "Muscle - Skeletal",
    "Lung",
    "Kidney - Cortex",
    "Ovary",
    "Testis",
]
CONTRASTS = [
    {"label": "dev", "ref": "young", "target": "mature"},
    {"label": "age", "ref": "mature", "target": "old"},
]
AGE_BIN_TO_GROUP = {
    "20-29": "young",
    "40-49": "mature",
    "50-59": "mature",
    "70-79": "old",
}
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25
MIN_DONORS = 3
N_WORKERS = 3
N_CPUS_PER_FIT = 4
MODEL = "Muse Spark"
HOUSEKEEPING_SYMBOLS = ["ACTB", "GAPDH", "B2M"]

set_seeds(42)
warnings.filterwarnings("ignore", category=FutureWarning)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def safe_tissue_name(tissue):
    return re.sub(r"[^A-Za-z0-9]+", "_", tissue).strip("_")


def load_sample_table():
    subj_path = GTEX_META / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
    samp_path = GTEX_META / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
    header = json.loads((GTEX_WORK / "gct_header.json").read_text(encoding="utf-8"))
    sample_ids = header["sample_ids"]
    subj = pd.read_csv(subj_path, sep="\t", dtype={"SUBJID": str, "AGE": str})
    samp = pd.read_csv(samp_path, sep="\t", low_memory=False)
    subj = subj.set_index("SUBJID")
    samp = samp[samp["SAMPID"].astype(str).isin(set(sample_ids))].copy()
    # SUBJID is the first two dash-separated parts of the SAMPID. A fixed
    # 10-character slice is wrong: 5,093 of 17,382 RNASEQ samples have a
    # 9-character SUBJID, and the slice left a trailing dash that matched
    # no subject. This is the repo loader's method (run_followup_gtex_v8.py).
    samp["SUBJID"] = samp["SAMPID"].astype(str).str.split("-").str[:2].str.join("-")
    samp["AGE"] = samp["SUBJID"].map(subj["AGE"])
    samp["SEX"] = samp["SUBJID"].map(subj["SEX"])
    samp = samp[samp["AGE"].notna() & samp["SMTSD"].notna() & samp["SEX"].notna()].copy()
    samp["age_group"] = samp["AGE"].map(AGE_BIN_TO_GROUP)
    samp = samp[samp["age_group"].notna()].copy()
    # SEX is 1 for male and 2 for female in the GTEx subject file. Compare
    # numerically: after the map the column is float (1.0 and 2.0), and a
    # string map on "1" and "2" misses both.
    samp["SEX"] = samp["SEX"].astype(float)
    if not set(samp["SEX"].unique()) <= {1.0, 2.0}:
        raise ValueError("Unmapped GTEx SEX values present")
    samp["sex"] = np.where(samp["SEX"] == 1.0, "male", "female")
    dupes = samp.duplicated(subset=["SMTSD", "SUBJID"]).sum()
    if dupes:
        raise ValueError(f"{dupes} donors have multiple samples in one tissue")
    return samp, sample_ids


def load_gene_table():
    genes = pd.read_csv(GTEX_WORK / "genes_meta.csv")
    biotypes = pd.read_csv(REF_DIR / "human-gencode-v26-gene-biotypes.csv")
    biotype_by_ensembl = dict(
        zip(biotypes["ensembl_id"].astype(str), biotypes["gene_biotype"].astype(str))
    )
    genes["biotype"] = genes["ensembl_id"].astype(str).map(biotype_by_ensembl)
    genes["biotype"] = genes["biotype"].fillna("unknown")
    return genes


def load_counts_for_tissue(sample_ids, tissue_sample_ids, genes):
    shape = json.loads((GTEX_WORK / "gct_header.json").read_text(encoding="utf-8"))["shape"]
    mmap = np.memmap(
        GTEX_WORK / "counts_i32.mmap", dtype=np.int32, mode="r", shape=tuple(shape)
    )
    col_index = {s: i for i, s in enumerate(sample_ids)}
    cols = [col_index[s] for s in tissue_sample_ids]
    counts = np.asarray(mmap[:, cols], dtype=np.int64)
    frame = pd.DataFrame(
        counts, index=genes["Description"].astype(str), columns=tissue_sample_ids
    )
    frame = frame.groupby(frame.index, sort=False).sum()
    return frame


def discover_tissues(samp):
    rows = []
    for tissue in TRACK2_TISSUES:
        part = samp[samp["SMTSD"] == tissue]
        row = {"tissue": tissue, "n_samples_total": len(part)}
        for group in ("young", "mature", "old"):
            row[f"n_donors_{group}"] = int(
                part.loc[part["age_group"] == group, "SUBJID"].nunique()
            )
        for contrast in CONTRASTS:
            ages = [contrast["ref"], contrast["target"]]
            label = contrast["label"]
            row[f"eligible_{label}"] = "yes" if all(
                row[f"n_donors_{age}"] >= MIN_DONORS for age in ages
            ) else "no"
        row["eligible_both"] = bool(
            row["eligible_dev"] == "yes" and row["eligible_age"] == "yes"
        )
        rows.append(row)
    return pd.DataFrame(rows)


def choose_design(metadata, target_level):
    design = "~ sex + age_group"
    sex_status = "kept"
    sex_reason = "sex varies and the intercept, sex, and age columns are full rank"
    if metadata["sex"].nunique() < 2:
        design = "~ age_group"
        sex_status = "dropped"
        sex_reason = "sex has no variation"
    else:
        design_matrix = np.column_stack(
            [
                np.ones(len(metadata)),
                (metadata["sex"].astype(str) == "male").astype(int),
                (metadata["age_group"].astype(str) == target_level).astype(int),
            ]
        )
        if np.linalg.matrix_rank(design_matrix) < design_matrix.shape[1]:
            design = "~ age_group"
            sex_status = "dropped"
            sex_reason = "sex is collinear with age group"
    return design, sex_status, sex_reason


def independent_uniform_bh(pvalues):
    adjusted = np.full(len(pvalues), np.nan, dtype=float)
    valid = pvalues.notna().to_numpy()
    if valid.any():
        adjusted[valid] = multipletests(
            pvalues.loc[valid].to_numpy(), method="fdr_bh"
        )[1]
    return adjusted


def load_human_clean(symbol, biotype):
    symbol = str(symbol)
    if not symbol or symbol.lower() == "nan":
        return False
    if symbol.startswith(("RPL", "RPS", "MT-")):
        return False
    if str(biotype) != "protein_coding":
        return False
    return True


def run_de(counts, metadata, ref_level, target_level, sig_prefix, hk_symbols):
    keep_genes = counts.columns[counts.sum(axis=0) >= 10]
    if len(keep_genes) == 0:
        raise ValueError("No genes pass the total-count filter of at least 10")
    sub_counts = counts[keep_genes].astype(int)
    design, sex_status, sex_reason = choose_design(metadata, target_level)
    contrast = ["age_group", target_level, ref_level]
    dds = DeseqDataSet(
        counts=sub_counts,
        metadata=metadata,
        design=design,
        refit_cooks=True,
        n_cpus=N_CPUS_PER_FIT,
        quiet=True,
    )
    dds.deseq2()

    stat_p0 = DeseqStats(
        dds, contrast=contrast, independent_filter=True,
        n_cpus=N_CPUS_PER_FIT, quiet=True,
    )
    stat_p0.summary()
    result = stat_p0.results_df.copy().rename(
        columns={"log2FoldChange": "log2FC", "padj": "FDR"}
    )

    stat_p1 = DeseqStats(
        dds, contrast=contrast, independent_filter=False,
        n_cpus=N_CPUS_PER_FIT, quiet=True,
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
    result["sex_term_status"] = sex_status
    result["sex_term_reason"] = sex_reason
    result["age_contrast"] = f"{target_level}_vs_{ref_level}"
    result.index.name = "index"

    size_factors = np.asarray(dds.obs["size_factors"], dtype=float).reshape(-1)
    normalized = sub_counts.to_numpy(dtype=float) / size_factors[:, None]
    normalized_means = {}
    for gene in hk_symbols:
        if gene not in sub_counts.columns:
            continue
        gene_idx = sub_counts.columns.get_loc(gene)
        means = {}
        for age in (ref_level, target_level):
            mask = (metadata["age_group"].astype(str) == age).to_numpy()
            means[age] = float(normalized[mask, gene_idx].mean())
        normalized_means[gene] = means
    diagnostics = {
        "design_actual": design,
        "sex_term_status": sex_status,
        "sex_term_reason": sex_reason,
        "n_tested_genes": len(result),
        "n_bh_pvalues": int(valid.sum()),
        "bh_max_abs_discrepancy": max_discrepancy,
        "bh_pass": bool(max_discrepancy <= 1e-10),
    }
    return result, diagnostics, normalized_means


def run_one_task(task):
    tissue, contrast, sample_ids, tissue_samples, genes, gene_biotype = task
    label = contrast["label"]
    ref_level = contrast["ref"]
    target_level = contrast["target"]
    sig_prefix = "dev" if label == "dev" else "age"
    start = time.time()
    meta = tissue_samples[
        tissue_samples["age_group"].isin([ref_level, target_level])
    ].copy()
    counts_all = load_counts_for_tissue(
        sample_ids, meta["SAMPID"].astype(str).tolist(), genes
    )
    # Samples are columns; transpose to samples x genes for PyDESeq2.
    counts = counts_all.T
    counts.index = meta.set_index("SAMPID").loc[counts.index, "SUBJID"].astype(str)
    metadata = meta.set_index("SUBJID").loc[counts.index, ["age_group", "sex"]].copy()
    metadata.index = counts.index
    metadata["age_group"] = pd.Categorical(
        metadata["age_group"], categories=[ref_level, target_level]
    )
    metadata["sex"] = pd.Categorical(metadata["sex"], categories=["female", "male"])
    if set(metadata["age_group"].astype(str)) != {ref_level, target_level}:
        raise AssertionError(f"Missing age group in {tissue}")
    result, diagnostics, normalized_means = run_de(
        counts, metadata, ref_level, target_level, sig_prefix, HOUSEKEEPING_SYMBOLS
    )
    result.insert(0, "tissue", tissue)
    result["gene_biotype"] = [
        gene_biotype.get(str(g), "unknown") for g in result.index
    ]
    unit_path = (
        RESULTS
        / f"followup-hyperfunction-v2-arm-c-gtex-{label}-de_{safe_tissue_name(tissue)}.csv"
    )
    result.to_csv(unit_path)
    n_p0 = int(result[f"P0_{sig_prefix}_significant"].sum())
    n_p1_before = int(result[f"P1_{sig_prefix}_significant_before_filters"].sum())
    orientation_rows = []
    for gene, means in normalized_means.items():
        if gene not in result.index:
            continue
        lfc = float(result.loc[gene, "log2FC"])
        if not np.isfinite(lfc) or lfc == 0:
            continue
        unadjusted_lfc = float(
            np.log2((means[target_level] + 1e-12) / (means[ref_level] + 1e-12))
        )
        orientation_rows.append(
            {
                "tissue": tissue,
                "contrast": label,
                "gene": gene,
                "log2FC": lfc,
                f"mean_normalized_{ref_level}": means[ref_level],
                f"mean_normalized_{target_level}": means[target_level],
                "unadjusted_normalized_log2FC": unadjusted_lfc,
                "sign_matches_normalized_means": bool(
                    np.sign(lfc) == np.sign(unadjusted_lfc)
                ),
            }
        )
    return {
        "tissue": tissue,
        "label": label,
        "n_donors_total": len(metadata),
        "n_p0": n_p0,
        "n_p1_before": n_p1_before,
        "diagnostics": diagnostics,
        "orientation_rows": orientation_rows,
        "used_donors": [
            {"donor_id": d, "age_group": a, "sex": s}
            for d, a, s in zip(
                metadata.index.astype(str),
                metadata["age_group"].astype(str),
                metadata["sex"].astype(str),
            )
        ],
        "p0_genes": [
            (str(g), float(r["log2FC"]), float(r["FDR"]), float(r["pvalue"]))
            for g, r in result[result[f"P0_{sig_prefix}_significant"]].iterrows()
        ],
        "p1_genes": [
            (str(g), float(r["log2FC"]), float(r["FDR_uniform"]), float(r["pvalue"]))
            for g, r in result[
                result[f"P1_{sig_prefix}_significant_before_filters"]
            ].iterrows()
            if load_human_clean(str(g), gene_biotype.get(str(g), "unknown"))
        ],
        "runtime_s": time.time() - start,
    }


def aggregate_genes(entries, fdr_column, gene_biotype):
    if not entries:
        return pd.DataFrame(
            columns=[
                "gene_symbol", "direction", "n_tissues_significant",
                "n_tissues_up", "n_tissues_down", "mean_log2FC", "min_FDR",
                "max_abs_log2FC", "tissues_list", "biotype",
            ]
        )
    frame = pd.DataFrame(
        entries, columns=["tissue", "gene_symbol", "log2FC", "FDR", "pvalue"]
    )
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
                "min_FDR": float(group["FDR"].min()),
                "max_abs_log2FC": float(group["log2FC"].abs().max()),
                "tissues_list": ";".join(tissues),
                "biotype": gene_biotype.get(str(gene), "unknown"),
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
    print(f"Arm C GTEx derivation started {start_time}", flush=True)
    samp, sample_ids = load_sample_table()
    genes = load_gene_table()
    # Symbol-level biotype: protein_coding if any Ensembl ID with that
    # symbol is protein_coding, else the first biotype seen.
    gene_biotype = {}
    for symbol, bio in zip(
        genes["Description"].astype(str), genes["biotype"].astype(str)
    ):
        if symbol not in gene_biotype:
            gene_biotype[symbol] = bio
        elif bio == "protein_coding":
            gene_biotype[symbol] = bio

    eligibility = discover_tissues(samp)
    eligibility_path = RESULTS / "followup-hyperfunction-v2-arm-c-gtex-eligibility.csv"
    eligibility.to_csv(eligibility_path, index=False)
    eligible = eligibility[eligibility["eligible_both"]].copy()
    print(
        f"Track 2 tissues: {len(eligibility)}; eligible for both "
        f"contrasts: {len(eligible)}: {eligible['tissue'].tolist()}",
        flush=True,
    )
    if eligible.empty:
        raise RuntimeError("No GTEx tissue is eligible for both contrasts")

    tasks = []
    for tissue in eligible["tissue"]:
        tissue_samples = samp[samp["SMTSD"] == tissue][
            ["SAMPID", "SUBJID", "age_group", "sex"]
        ].copy()
        for contrast in CONTRASTS:
            tasks.append(
                (str(tissue), contrast, sample_ids, tissue_samples, genes, gene_biotype)
            )
    print(f"Running {len(tasks)} DE fits with {N_WORKERS} workers", flush=True)
    ctx = get_context("fork")
    with ctx.Pool(N_WORKERS) as pool:
        outputs = pool.map(run_one_task, tasks)
    for out in sorted(outputs, key=lambda o: (o["tissue"], o["label"])):
        label = out["label"]
        print(
            f"{out['tissue']} {label}: "
            f"design={out['diagnostics']['design_actual']}, "
            f"BH max diff={out['diagnostics']['bh_max_abs_discrepancy']:.3g}, "
            f"runtime={out['runtime_s']:.1f}s",
            flush=True,
        )

    summary = {
        "model": MODEL,
        "derivation_start_utc": start_time,
        "n_tissues_evaluated": len(eligibility),
        "n_eligible_tissues_both": len(eligible),
    }
    for contrast in CONTRASTS:
        label = contrast["label"]
        sig_prefix = "dev" if label == "dev" else "age"
        outs = [o for o in outputs if o["label"] == label]
        ranking_rows = []
        bh_rows = []
        orientation_rows = []
        used_donor_rows = []
        p0_entries = []
        p1_entries = []
        for out in outs:
            ranking_rows.append(
                {
                    "tissue": out["tissue"],
                    "n_donors_total": out["n_donors_total"],
                    f"n_de_p0_{label}": out["n_p0"],
                    "n_de_uniform_before_clean": out["n_p1_before"],
                    **out["diagnostics"],
                    "runtime_s": out["runtime_s"],
                }
            )
            bh_rows.append({"tissue": out["tissue"], **out["diagnostics"]})
            orientation_rows.extend(out["orientation_rows"])
            for d in out["used_donors"]:
                used_donor_rows.append({**d, "tissue": out["tissue"]})
            for gene, lfc, fdr, p in out["p0_genes"]:
                p0_entries.append(
                    {
                        "tissue": out["tissue"],
                        "gene_symbol": gene,
                        "log2FC": lfc,
                        "FDR": fdr,
                        "pvalue": p,
                    }
                )
            for gene, lfc, fdr, p in out["p1_genes"]:
                p1_entries.append(
                    {
                        "tissue": out["tissue"],
                        "gene_symbol": gene,
                        "log2FC": lfc,
                        "FDR": fdr,
                        "pvalue": p,
                    }
                )
        ranking = pd.DataFrame(ranking_rows).sort_values(
            [f"n_de_p0_{label}", "tissue"], ascending=[False, True]
        )
        ranking.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-gtex-{label}-tissue-ranking.csv",
            index=False,
        )
        bh_check = pd.DataFrame(bh_rows)
        bh_check.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-gtex-{label}-bh-check.csv",
            index=False,
        )
        orientation = pd.DataFrame(orientation_rows)
        orientation.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-gtex-{label}-orientation-check.csv",
            index=False,
        )
        p0 = aggregate_genes(p0_entries, "FDR", gene_biotype)
        p1 = aggregate_genes(p1_entries, "FDR", gene_biotype)
        p0.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-gtex-{label}-p0-genes.csv",
            index=False,
        )
        p1.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-gtex-{label}-p1-genes.csv",
            index=False,
        )
        p0_counts = direction_counts(p0)
        p1_counts = direction_counts(p1)
        max_bh = float(bh_check["bh_max_abs_discrepancy"].max())
        bh_pass = bool(bh_check["bh_pass"].all())
        orientation_pass = orientation[orientation["sign_matches_normalized_means"]]
        if orientation_pass.empty:
            raise AssertionError(f"Failed log2FC orientation assertion ({label})")
        orientation_example = orientation_pass.iloc[0]
        print(
            f"Orientation passed ({label}): "
            f"{orientation_example['tissue']} {orientation_example['gene']} "
            f"log2FC={orientation_example['log2FC']:.4f}",
            flush=True,
        )
        summary[f"{label}_p0_total"] = p0_counts["total"]
        summary[f"{label}_p0_up"] = p0_counts["up"]
        summary[f"{label}_p0_down"] = p0_counts["down"]
        summary[f"{label}_p1_total"] = p1_counts["total"]
        summary[f"{label}_p1_up"] = p1_counts["up"]
        summary[f"{label}_p1_down"] = p1_counts["down"]
        summary[f"{label}_bh_recomputation_pass"] = bh_pass
        summary[f"{label}_bh_max_abs_discrepancy"] = max_bh
        summary[f"{label}_top_tissue"] = ranking.iloc[0]["tissue"]
        used_donors = pd.DataFrame(used_donor_rows).drop_duplicates("donor_id")
        for age in (contrast["ref"], contrast["target"]):
            summary[f"{label}_used_{age}_female_donors"] = int(
                ((used_donors["age_group"] == age) & (used_donors["sex"] == "female")).sum()
            )
            summary[f"{label}_used_{age}_male_donors"] = int(
                ((used_donors["age_group"] == age) & (used_donors["sex"] == "male")).sum()
            )
        if not bh_pass:
            raise AssertionError(
                f"BH recomputation mismatch ({label}): max difference {max_bh}"
            )

    summary["derivation_end_utc"] = utc_now()
    summary["derivation_duration_s"] = time.time() - start_clock
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-c-gtex-summary.csv", index=False
    )
    print(f"Arm C GTEx derivation finished {summary['derivation_end_utc']}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
