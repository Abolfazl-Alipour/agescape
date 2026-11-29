#!/usr/bin/env python3
"""
Derive human developmental and aging signatures for hyperfunction v2,
Arm C (Yazar blood single-cell data).

Units are the Yazar blood cell types. The donor is the inferential unit,
never the cell. Donor age groups, pre-specified: young 20 to 39 years,
mature 40 to 59 years, old 60 years and older. Donors younger than 20
are excluded. Contrasts: developmental young vs mature, aging mature vs
old.

Cell filtering reuses the repo's established Yazar reconciliation
(scripts/run_followup_between_subject_gao_yazar.py): disease normal,
assay 10x 3' v2, suspension type cell, development stage ending in
"-year-old stage", and the doublet label "peripheral blood mononuclear
cell" excluded.

Method, same as the mouse template: PyDESeq2, design sex plus age group,
eligibility at least 3 donors and at least 50 cells on both sides per
cell type, the floor-10 rule (at least 3 donors per age each contributing
at least 10 cells), uniform BH (independent_filter=False) with an
independent BH recomputation, FDR below 0.05, absolute log2FC at least
0.25, and the same clean-gene filters adapted to human (below). X holds
raw counts (verified: row sums equal nCount_RNA exactly).

Clean-gene filter, human adaptation: gene biotype from the h5ad var
table (feature_type, NOT feature_biotype, which is the literal string
"gene" for all 35,528 rows) must be protein_coding; gene symbols
starting with RPL, RPS, or MT- (ribosomal and mitochondrial) are
removed, mirroring the mouse Rpl/Rps/mt- rule; genes with an empty
symbol are removed. There is no mouse Gm/Rik rule for human. The gene
symbol is feature_name; for the 10,194 genes whose feature_name is
just their Ensembl ID, the symbol is resolved from GENCODE v26
(data/reference/human-gencode-v26-gene-biotypes.csv); genes with no
symbol anywhere keep their Ensembl ID as the key. Duplicate symbols
(10 in the var table) are collapsed by summing counts, so the gene key
is the symbol throughout, matching the mouse template and the GTEx arm.

Fits run in parallel (4 workers, 2 CPUs each for PyDESeq2) because the
aging contrast has up to about 870 donors per cell type.

P0 preserves the original M2 independent-filtering DE rule. P1 preserves
the original uniform-BH, floor-10, clean-gene, unit-pooling, and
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
from multiprocessing import get_context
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

YAZAR_H5AD = Path("/home/reza/projects/agescape-revision-data/tmp_organs/hcata/yazar_1e44db10.h5ad")
RESULTS = REPO / "results"
REF_DIR = REPO / "data" / "reference"
RESULTS.mkdir(exist_ok=True)

DOUBLET_LABEL = "peripheral blood mononuclear cell"
CONTRASTS = [
    {"label": "dev", "ref": "young_20_39", "target": "mature_40_59"},
    {"label": "age", "ref": "mature_40_59", "target": "old_60plus"},
]
AGE_GROUPS = ["young_20_39", "mature_40_59", "old_60plus"]
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25
MIN_DONORS = 3
MIN_CELLS = 50
FLOOR10_CELLS = 10
N_WORKERS = 4
N_CPUS_PER_FIT = 2
MODEL = "Muse Spark"
HOUSEKEEPING_SYMBOLS = ["ACTB", "GAPDH", "B2M"]

set_seeds(42)
warnings.filterwarnings("ignore", category=FutureWarning)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def safe_unit_name(unit):
    return re.sub(r"[^A-Za-z0-9]+", "_", unit).strip("_")


def load_donor_table():
    donors = pd.read_csv(RESULTS / "followup-hcata-yazar-donors.csv")
    donors["donor_id"] = donors["donor_id"].astype(str)
    donors["age_group"] = pd.cut(
        donors["age_years"].astype(float),
        bins=[-np.inf, 20, 40, 60, np.inf],
        labels=["lt20", "young_20_39", "mature_40_59", "old_60plus"],
        right=False,
    ).astype(str)
    donors["sex"] = donors["sex"].astype(str)
    return donors


def load_base_mask(obs):
    return (
        (obs["disease"].astype(str) == "normal")
        & (obs["assay"].astype(str) == "10x 3' v2")
        & (obs["suspension_type"].astype(str) == "cell")
        & (obs["development_stage"].astype(str).str.endswith("-year-old stage"))
        & (obs["cell_type"].astype(str) != DOUBLET_LABEL)
    ).to_numpy(dtype=bool)


def discover_units():
    donors = load_donor_table()
    donor_age = dict(zip(donors["donor_id"], donors["age_group"]))
    donor_sex = dict(zip(donors["donor_id"], donors["sex"]))
    adata = ad.read_h5ad(YAZAR_H5AD, backed="r")
    obs = adata.obs.copy()
    keep = load_base_mask(obs)
    obs = obs[keep].copy()
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs["age_group"] = obs["donor_id"].map(donor_age)
    obs = obs[obs["age_group"].isin(AGE_GROUPS)].copy()
    var = adata.var.copy()
    adata.file.close()
    rows = []
    for cell_type, part in obs.groupby("cell_type", observed=True):
        row = {"cell_type": str(cell_type)}
        for group in AGE_GROUPS:
            group_df = part[part["age_group"] == group]
            row[f"n_cells_{group}"] = len(group_df)
            row[f"n_donors_{group}"] = group_df["donor_id"].nunique()
            cells_per_donor = group_df.groupby("donor_id", observed=True).size()
            row[f"donors_ge10_{group}"] = int((cells_per_donor >= FLOOR10_CELLS).sum())
        for contrast in CONTRASTS:
            ages = [contrast["ref"], contrast["target"]]
            label = contrast["label"]
            row[f"eligible_{label}"] = "yes" if all(
                row[f"n_donors_{age}"] >= MIN_DONORS
                and row[f"n_cells_{age}"] >= MIN_CELLS
                for age in ages
            ) else "no"
            row[f"floor10_eligible_{label}"] = bool(
                row[f"eligible_{label}"] == "yes"
                and all(row[f"donors_ge10_{age}"] >= MIN_DONORS for age in ages)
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
        ["eligible_both", "n_cells_mature_40_59", "cell_type"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    return eligibility, donor_age, donor_sex, var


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
    cell_type, contrast, donor_age, donor_sex, gene_meta, hk_symbols = task
    label = contrast["label"]
    ref_level = contrast["ref"]
    target_level = contrast["target"]
    sig_prefix = "dev" if label == "dev" else "age"
    start = time.time()
    adata = ad.read_h5ad(YAZAR_H5AD, backed="r")
    obs = adata.obs.copy()
    obs["donor_id"] = obs["donor_id"].astype(str)
    obs["age_group"] = obs["donor_id"].map(donor_age)
    # The mask must be built on the FULL obs and applied to the full
    # AnnData. Building it after the base-mask filter gives a mask
    # shorter than the AnnData (1,248,849 kept cells of 1,248,980),
    # which AnnData rejects as a shape mismatch.
    mask = (
        load_base_mask(obs)
        & (obs["cell_type"].astype(str) == cell_type)
        & (obs["age_group"].isin([ref_level, target_level]))
    ).to_numpy()
    sub = adata[mask].to_memory()
    sub_obs = sub.obs.copy()
    sub_obs["donor_id"] = sub_obs["donor_id"].astype(str)
    sub_obs["age_group"] = sub_obs["donor_id"].map(donor_age)
    sub_obs["sex"] = sub_obs["donor_id"].map(donor_sex)
    if sub_obs["donor_id"].isna().any() or sub_obs["sex"].isna().any():
        raise ValueError(f"Missing donor metadata in {cell_type}")
    donor_ids = sorted(sub_obs["donor_id"].unique().tolist())
    donor_index = {d: i for i, d in enumerate(donor_ids)}
    rows_idx = np.array([donor_index[d] for d in sub_obs["donor_id"]], dtype=np.int64)
    indicator = sp.csr_matrix(
        (np.ones(len(rows_idx)), (rows_idx, np.arange(len(rows_idx)))),
        shape=(len(donor_ids), len(rows_idx)),
    )
    counts_mat = np.asarray((indicator @ sub.X).todense(), dtype=np.int64)
    if (counts_mat < 0).any():
        raise ValueError(f"Non-count expression values in {cell_type}")
    counts_df = pd.DataFrame(counts_mat, index=donor_ids, columns=sub.var_names)
    # Collapse duplicate gene symbols by summing counts (10 duplicates in
    # the Yazar var table), so the gene key is the symbol throughout,
    # matching the mouse template and the GTEx arm.
    symbol_of = {
        str(e): gene_meta.get(str(e), ("", ""))[0] for e in counts_df.columns
    }
    biotype_of = {
        str(e): gene_meta.get(str(e), ("", ""))[1] for e in counts_df.columns
    }
    symbol_biotype = {}
    symbol_ensembl = {}
    for ensembl_id in sub.var_names.astype(str):
        symbol = symbol_of[ensembl_id]
        symbol_ensembl.setdefault(symbol, []).append(ensembl_id)
        bio = biotype_of[ensembl_id]
        if symbol not in symbol_biotype:
            symbol_biotype[symbol] = bio
        elif bio == "protein_coding":
            symbol_biotype[symbol] = bio
    counts_df.columns = [symbol_of[str(c)] for c in counts_df.columns]
    counts_df = counts_df.T.groupby(level=0, sort=False).sum().T
    metadata = pd.DataFrame(
        [
            {
                "donor_id": d,
                "age_group": donor_age[d],
                "sex": donor_sex[d],
            }
            for d in donor_ids
        ],
        index=donor_ids,
    )
    metadata["age_group"] = pd.Categorical(
        metadata["age_group"], categories=[ref_level, target_level]
    )
    metadata["sex"] = pd.Categorical(metadata["sex"], categories=["female", "male"])
    if set(metadata["age_group"].astype(str)) != {ref_level, target_level}:
        raise AssertionError(f"Missing age group in {cell_type}")
    result, diagnostics, normalized_means = run_de(
        counts_df, metadata, ref_level, target_level, sig_prefix, hk_symbols
    )
    result.insert(0, "cell_type", cell_type)
    result["gene_biotype"] = [
        symbol_biotype.get(str(g), "unknown") for g in result.index
    ]
    result["ensembl_ids"] = [
        ";".join(symbol_ensembl.get(str(g), [])) for g in result.index
    ]
    unit_path = (
        RESULTS
        / f"followup-hyperfunction-v2-arm-c-yazar-{label}-de_{safe_unit_name(cell_type)}.csv"
    )
    result.to_csv(unit_path)
    adata.file.close()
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
                "cell_type": cell_type,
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
        "cell_type": cell_type,
        "label": label,
        "n_donors_total": len(metadata),
        "n_cells_total": int(mask.sum()),
        f"n_de_p0_{label}": n_p0,
        "n_de_uniform_before_clean": n_p1_before,
        "diagnostics": diagnostics,
        "orientation_rows": orientation_rows,
        "used_donors": [
            {"donor_id": d, "age_group": donor_age[d], "sex": donor_sex[d]}
            for d in donor_ids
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
            if load_human_clean(str(g), symbol_biotype.get(str(g), "unknown"))
        ],
        "runtime_s": time.time() - start,
    }


def aggregate_genes(entries, fdr_column, gene_meta):
    if not entries:
        return pd.DataFrame(
            columns=[
                "gene_symbol", "ensembl_ids", "direction",
                "n_cell_types_significant", "n_cell_types_up", "n_cell_types_down",
                "mean_log2FC", "min_FDR", "max_abs_log2FC", "cell_types_list",
                "biotype",
            ]
        )
    frame = pd.DataFrame(
        entries, columns=["cell_type", "gene_symbol", "log2FC", "FDR", "pvalue"]
    )
    symbol_biotype = {}
    symbol_ensembl = {}
    for ensembl_id, (symbol, bio) in gene_meta.items():
        if not symbol:
            continue
        symbol_ensembl.setdefault(symbol, []).append(ensembl_id)
        if symbol not in symbol_biotype:
            symbol_biotype[symbol] = bio
        elif bio == "protein_coding":
            symbol_biotype[symbol] = bio
    rows = []
    for gene, group in frame.groupby("gene_symbol", sort=True):
        units = sorted(group["cell_type"].unique())
        mean_lfc = float(group["log2FC"].mean())
        rows.append(
            {
                "gene_symbol": gene,
                "ensembl_ids": ";".join(sorted(symbol_ensembl.get(str(gene), []))),
                "direction": "UP" if mean_lfc > 0 else "DOWN",
                "n_cell_types_significant": len(units),
                "n_cell_types_up": int((group["log2FC"] > 0).sum()),
                "n_cell_types_down": int((group["log2FC"] < 0).sum()),
                "mean_log2FC": mean_lfc,
                "min_FDR": float(group["FDR"].min()),
                "max_abs_log2FC": float(group["log2FC"].abs().max()),
                "cell_types_list": ";".join(units),
                "biotype": symbol_biotype.get(str(gene), "unknown"),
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
    print(f"Arm C Yazar derivation started {start_time}", flush=True)
    if not YAZAR_H5AD.exists():
        raise FileNotFoundError(f"Missing Yazar data: {YAZAR_H5AD}")

    eligibility, donor_age, donor_sex, var = discover_units()
    eligibility_path = RESULTS / "followup-hyperfunction-v2-arm-c-yazar-eligibility.csv"
    eligibility.to_csv(eligibility_path, index=False)
    eligible = eligibility[eligibility["eligible_both"]].copy()
    print(
        f"Evaluated {len(eligibility)} cell types; {len(eligible)} eligible "
        f"for both contrasts; "
        f"{int(eligibility['floor10_both'].sum())} pass floor-10 in both",
        flush=True,
    )
    if eligible.empty:
        raise RuntimeError("No Yazar cell type is eligible for both contrasts")

    # Gene metadata: the symbol is feature_name, and the biotype is
    # feature_type. The var table's feature_biotype column is the
    # literal string "gene" for all 35,528 rows and must NOT be used:
    # using it made the clean filter drop every gene, so the first run
    # produced 0 P1 genes in both contrasts. This is also the repo's
    # own convention (run_followup_11pt_block4_reverse_transport.py
    # uses feature_name plus feature_type). For the 10,194 genes whose
    # feature_name is just their Ensembl ID, the symbol is resolved
    # from GENCODE v26 (data/reference/human-gencode-v26-gene-biotypes.csv,
    # 7,890 of them have a GENCODE symbol); genes with no symbol
    # anywhere keep their Ensembl ID as the key.
    gencode = pd.read_csv(REF_DIR / "human-gencode-v26-gene-biotypes.csv")
    gencode_symbol = dict(
        zip(
            gencode["ensembl_id"].astype(str),
            gencode["gene_symbol"].astype(str),
        )
    )
    gene_meta = {}
    for ensembl_id, feature_name, feature_type in zip(
        var.index.astype(str),
        var["feature_name"].astype(str),
        var["feature_type"].astype(str),
    ):
        symbol = str(feature_name)
        if symbol == ensembl_id:
            symbol = gencode_symbol.get(ensembl_id, ensembl_id)
        gene_meta[ensembl_id] = (symbol, str(feature_type))
    n_resolved = sum(
        1 for e, (s, _) in gene_meta.items()
        if s != e and var.loc[e, "feature_name"] == e
    )
    print(
        f"Gene metadata: {len(gene_meta)} genes, {n_resolved} Ensembl-ID "
        f"names resolved to GENCODE v26 symbols",
        flush=True,
    )
    known_symbols = {s for (_, (s, _)) in gene_meta.items()}
    hk_symbols = [s for s in HOUSEKEEPING_SYMBOLS if s in known_symbols]
    print(f"Housekeeping orientation genes resolved: {hk_symbols}", flush=True)

    floor10 = {
        row.cell_type: bool(row.floor10_both) for row in eligible.itertuples(index=False)
    }
    tasks = []
    for cell_type in eligible["cell_type"]:
        for contrast in CONTRASTS:
            tasks.append(
                (str(cell_type), contrast, donor_age, donor_sex, gene_meta, hk_symbols)
            )
    print(f"Running {len(tasks)} DE fits with {N_WORKERS} workers", flush=True)
    ctx = get_context("fork")
    with ctx.Pool(N_WORKERS) as pool:
        outputs = pool.map(run_one_task, tasks)
    for out in sorted(outputs, key=lambda o: (o["cell_type"], o["label"])):
        label = out["label"]
        print(
            f"{out['cell_type']} {label}: P0 DE={out[f'n_de_p0_{label}']}, "
            f"uniform-BH DE before clean={out['n_de_uniform_before_clean']}, "
            f"design={out['diagnostics']['design_actual']}, "
            f"BH max diff={out['diagnostics']['bh_max_abs_discrepancy']:.3g}, "
            f"runtime={out['runtime_s']:.1f}s",
            flush=True,
        )

    summary = {
        "model": MODEL,
        "derivation_start_utc": start_time,
        "n_cell_types_evaluated": len(eligibility),
        "n_eligible_cell_types_both": len(eligible),
        "n_floor10_both": int(eligibility["floor10_both"].sum()),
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
                    "cell_type": out["cell_type"],
                    "n_donors_total": out["n_donors_total"],
                    "n_cells_total": out["n_cells_total"],
                    f"n_de_p0_{label}": out[f"n_de_p0_{label}"],
                    "n_de_uniform_before_clean": out["n_de_uniform_before_clean"],
                    f"floor10_eligible_{label}": floor10[out["cell_type"]],
                    **out["diagnostics"],
                    "runtime_s": out["runtime_s"],
                }
            )
            bh_rows.append({"cell_type": out["cell_type"], **out["diagnostics"]})
            orientation_rows.extend(out["orientation_rows"])
            for d in out["used_donors"]:
                used_donor_rows.append({**d, "cell_type": out["cell_type"]})
            for gene, lfc, fdr, p in out["p0_genes"]:
                p0_entries.append(
                    {
                        "cell_type": out["cell_type"],
                        "gene_symbol": gene,
                        "log2FC": lfc,
                        "FDR": fdr,
                        "pvalue": p,
                    }
                )
            if floor10[out["cell_type"]]:
                for gene, lfc, fdr, p in out["p1_genes"]:
                    p1_entries.append(
                        {
                            "cell_type": out["cell_type"],
                            "gene_symbol": gene,
                            "log2FC": lfc,
                            "FDR": fdr,
                            "pvalue": p,
                        }
                    )
        ranking = pd.DataFrame(ranking_rows).sort_values(
            [f"n_de_p0_{label}", "cell_type"], ascending=[False, True]
        )
        ranking.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-yazar-{label}-cell-type-ranking.csv",
            index=False,
        )
        bh_check = pd.DataFrame(bh_rows)
        bh_check.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-yazar-{label}-bh-check.csv",
            index=False,
        )
        orientation = pd.DataFrame(orientation_rows)
        orientation.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-yazar-{label}-orientation-check.csv",
            index=False,
        )
        p0 = aggregate_genes(p0_entries, "FDR", gene_meta)
        p1 = aggregate_genes(p1_entries, "FDR", gene_meta)
        p0.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-yazar-{label}-p0-genes.csv",
            index=False,
        )
        p1.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-c-yazar-{label}-p1-genes.csv",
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
            f"{orientation_example['cell_type']} {orientation_example['gene']} "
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
        summary[f"{label}_top_cell_type"] = ranking.iloc[0]["cell_type"]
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
        RESULTS / "followup-hyperfunction-v2-arm-c-yazar-summary.csv", index=False
    )
    print(f"Arm C Yazar derivation finished {summary['derivation_end_utc']}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
