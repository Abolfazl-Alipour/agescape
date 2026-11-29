#!/usr/bin/env python3
"""
Derive bulk-tissue developmental and aging signatures for hyperfunction v2,
Arm B (mouse, bulk and totality).

For each tissue (organ), all cells of that tissue are pooled into one
pseudobulk per mouse (counts summed across all cells of the tissue for
each mouse). The mouse (donor) is the sample and the inferential unit.
Two contrasts are derived in each tissue with the same method as the v1
developmental derivation and the mature P1m derivation: PyDESeq2, design
sex plus age group, eligibility at least 3 mice and at least 50 cells on
both sides per contrast, the floor-10 rule (at least 3 mice per age each
contributing at least 10 cells), uniform BH (independent_filter=False)
with an independent BH recomputation, FDR below 0.05, absolute log2FC
at least 0.25, and the same clean-gene filters.

Contrasts:
- Developmental (dev): 3m vs 18m. Positive log2FC means up from 3m to 18m.
- Aging (age): 18m vs 30m. Positive log2FC means up from 18m to 30m.
Animals aged 1m, 21m, or 24m are excluded.

A tissue is derived only when it is eligible for BOTH contrasts. The
feasibility probe (scripts/check_hyperfunction_v2_feasibility.py) found
2 such tissues (Kidney and Lung); this script re-derives eligibility
from the data and derives exactly the tissues that qualify here.

Clean-gene filter, bulk adaptation: the filter is the same as the v1
per-unit filter, with the unit set to the tissue name. Because a bulk
tissue contains all of its cell types, the two unit-specific exclusions
are applied at tissue level: Mgp and Col3a1 are excluded from Lung bulk
(Lung bulk contains immune cells) and Ins1 and Ins2 are excluded from
Kidney bulk. Everything else (Gm, -ps, and Rik labels, non-protein-coding
or unknown biotypes, ribosomal and mitochondrial prefixes, Rn45s) is
unchanged.

P0 preserves the original M2 independent-filtering DE rule. P1 preserves
the original uniform-BH, floor-10, clean-gene, tissue-pooling, and
mean-log2FC direction rules. P2/P3 sex-dimorphic and immediate-early
filters do not apply.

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

DATA_DIR = REPO / "data" / "interim"
REF_DIR = REPO / "data" / "reference"
RESULTS = REPO / "results"
RESULTS.mkdir(exist_ok=True)

AGES = ["3m", "18m", "30m"]
CONTRASTS = [
    {"label": "dev", "ref": "3m", "target": "18m", "ages": ["3m", "18m"]},
    {"label": "age", "ref": "18m", "target": "30m", "ages": ["18m", "30m"]},
]
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25
MIN_MICE = 3
MIN_CELLS = 50
FLOOR10_CELLS = 10
POSITIVE_CONTROLS = ["Cdkn2a", "Spp1", "Apoe", "Igfbp3", "Lgals3"]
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
        n_mice = int(row[f"n_mice_{age}"])
        n_cells = int(row[f"n_cells_{age}"])
        if n_mice == 0 and n_cells == 0:
            reasons.append(f"no {age} mice or cells")
        else:
            if n_mice < MIN_MICE:
                reasons.append(f"{age} has {n_mice} mice, requires at least {MIN_MICE}")
            if n_cells < MIN_CELLS:
                reasons.append(f"{age} has {n_cells} cells, requires at least {MIN_CELLS}")
    return "; ".join(reasons) if reasons else "eligible"


def discover_tissues():
    rows = []
    mouse_rows = []
    paths = sorted(DATA_DIR.glob("m1-qc-cleaned-*.h5ad"))
    if not paths:
        raise FileNotFoundError("No per-tissue m1-qc-cleaned-*.h5ad inputs found")
    for path in paths:
        tissue = path.name.replace("m1-qc-cleaned-", "").replace(".h5ad", "")
        adata = ad.read_h5ad(path, backed="r")
        required = {"age", "sex", "mouse.id", "tissue"}
        missing = required.difference(adata.obs.columns)
        if missing:
            raise KeyError(f"{path.name} lacks required obs columns: {sorted(missing)}")
        primary_obs = adata.obs[adata.obs["age"].isin(AGES)].copy()
        if not set(primary_obs["age"].unique()).issubset(set(AGES)):
            raise AssertionError(f"Age leakage in {path.name}")
        mouse_meta = primary_obs[["mouse.id", "age", "sex"]].drop_duplicates()
        counts_per_mouse = mouse_meta.groupby("mouse.id", observed=True)[["age", "sex"]].nunique()
        if (counts_per_mouse > 1).any().any():
            raise AssertionError(f"Inconsistent mouse age or sex in {path.name}")
        for record in mouse_meta.drop_duplicates("mouse.id").to_dict("records"):
            mouse_rows.append({**record, "source_file": path.name})
        row = {"tissue": tissue, "source_file": path.name}
        for age in AGES:
            age_df = primary_obs[primary_obs["age"] == age]
            row[f"n_cells_{age}"] = len(age_df)
            row[f"n_mice_{age}"] = age_df["mouse.id"].nunique()
            row[f"n_{age}_female_mice"] = age_df.loc[
                age_df["sex"] == "female", "mouse.id"
            ].nunique()
            row[f"n_{age}_male_mice"] = age_df.loc[
                age_df["sex"] == "male", "mouse.id"
            ].nunique()
            cells_per_mouse = age_df.groupby("mouse.id", observed=True).size()
            row[f"mice_ge10_{age}"] = int((cells_per_mouse >= FLOOR10_CELLS).sum())
        for contrast in CONTRASTS:
            ages = contrast["ages"]
            label = contrast["label"]
            row[f"eligible_{label}"] = "yes" if all(
                row[f"n_mice_{age}"] >= MIN_MICE and row[f"n_cells_{age}"] >= MIN_CELLS
                for age in ages
            ) else "no"
            row[f"ineligibility_reason_{label}"] = ineligibility_reason(row, ages)
            row[f"floor10_eligible_{label}"] = bool(
                row[f"eligible_{label}"] == "yes"
                and all(row[f"mice_ge10_{age}"] >= MIN_MICE for age in ages)
            )
        row["eligible_both"] = bool(
            row["eligible_dev"] == "yes" and row["eligible_age"] == "yes"
        )
        row["floor10_both"] = bool(
            row["floor10_eligible_dev"] and row["floor10_eligible_age"]
        )
        rows.append(row)
        adata.file.close()
    eligibility = pd.DataFrame(rows)
    eligibility = eligibility.sort_values(
        ["eligible_both", "n_cells_18m", "tissue"], ascending=[False, False, True]
    ).reset_index(drop=True)
    source_mice = pd.DataFrame(mouse_rows).drop_duplicates(["mouse.id", "age", "sex"])
    return eligibility, source_mice, len(paths)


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


def run_de(counts, metadata, ref_level, target_level, sig_prefix):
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
    result["sex_term_status"] = sex_status
    result["sex_term_reason"] = sex_reason
    result["age_contrast"] = f"{target_level}_vs_{ref_level}"
    result.index.name = "index"

    size_factors = np.asarray(dds.obs["size_factors"], dtype=float).reshape(-1)
    normalized = sub_counts.to_numpy(dtype=float) / size_factors[:, None]
    normalized_means = {}
    for gene in POSITIVE_CONTROLS:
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


def pseudobulk_tissue(adata, tissue, ages):
    mask = (
        (adata.obs["tissue"] == tissue)
        & (adata.obs["age"].isin(ages))
    )
    sub = adata[mask].to_memory()
    if not set(sub.obs["age"].unique()).issubset(set(ages)):
        raise AssertionError(f"Age leakage in {tissue}")
    if sub.obs["mouse.id"].isna().any() or sub.obs["sex"].isna().any():
        raise ValueError(f"Missing mouse or sex metadata in {tissue}")
    mouse_ids = []
    metadata_rows = []
    bulk_rows = []
    for mouse_id, mouse_df in sub.obs.groupby("mouse.id", observed=True):
        if mouse_df["age"].nunique() != 1 or mouse_df["sex"].nunique() != 1:
            raise AssertionError(f"Inconsistent mouse metadata in {tissue}")
        cell_idx = np.where((sub.obs["mouse.id"] == mouse_id).to_numpy())[0]
        counts = np.asarray(sub.X[cell_idx].sum(axis=0)).reshape(-1)
        if (counts < 0).any() or not np.allclose(counts, np.rint(counts)):
            raise ValueError(f"Non-count expression values in {tissue}")
        bulk_rows.append(counts)
        mouse_ids.append(str(mouse_id))
        metadata_rows.append(
            {
                "mouse.id": str(mouse_id),
                "age_group": str(mouse_df["age"].iloc[0]),
                "sex": str(mouse_df["sex"].iloc[0]),
            }
        )
    counts_df = pd.DataFrame(bulk_rows, index=mouse_ids, columns=sub.var_names)
    metadata = pd.DataFrame(metadata_rows, index=mouse_ids)
    metadata["age_group"] = pd.Categorical(metadata["age_group"], categories=ages)
    metadata["sex"] = pd.Categorical(metadata["sex"], categories=["female", "male"])
    if set(metadata["age_group"].astype(str)) != set(ages):
        raise AssertionError(f"Missing age group in {tissue}")
    return counts_df, metadata, len(sub)


def load_bulk_clean(gene, tissue, biotypes):
    """Same clean-gene filter as the per-unit derivations, applied at
    tissue level for bulk. Lung bulk contains immune cells, so Mgp and
    Col3a1 are excluded there; Kidney bulk excludes Ins1 and Ins2."""
    gene = str(gene)
    if re.match(r"^Gm\d+$", gene):
        return False
    if re.search(r"-ps\d*$", gene):
        return False
    if re.match(r"^[0-9A-Z]+Rik$", gene):
        return False
    if gene.startswith(("Rpl", "Rps", "mt-", "Mrp", "MT-")) or gene == "Rn45s":
        return False
    if biotypes.get(gene, "unknown") != "protein_coding":
        return False
    if tissue == "Lung" and gene in ["Mgp", "Col3a1"]:
        return False
    if tissue == "Kidney" and gene in ["Ins1", "Ins2"]:
        return False
    return True


def aggregate_genes(entries, fdr_column, ortholog_map, biotypes, chromosomes):
    if not entries:
        return pd.DataFrame(
            columns=[
                "mouse_gene_symbol", "human_ortholog", "direction", "n_tissues_significant",
                "n_tissues_up", "n_tissues_down", "mean_log2FC", "min_FDR",
                "max_abs_log2FC", "tissues_list", "biotype", "chromosome",
            ]
        )
    frame = pd.DataFrame(entries)
    rows = []
    for gene, group in frame.groupby("mouse_gene_symbol", sort=True):
        tissues = sorted(group["tissue"].unique())
        mean_lfc = float(group["log2FC"].mean())
        rows.append(
            {
                "mouse_gene_symbol": gene,
                "human_ortholog": ortholog_map.get(gene, pd.NA),
                "direction": "UP" if mean_lfc > 0 else "DOWN",
                "n_tissues_significant": len(tissues),
                "n_tissues_up": int((group["log2FC"] > 0).sum()),
                "n_tissues_down": int((group["log2FC"] < 0).sum()),
                "mean_log2FC": mean_lfc,
                "min_FDR": float(group[fdr_column].min()),
                "max_abs_log2FC": float(group["log2FC"].abs().max()),
                "tissues_list": ";".join(tissues),
                "biotype": biotypes.get(gene, "unknown"),
                "chromosome": chromosomes.get(gene, "unknown"),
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
    print(f"Arm B bulk derivation started {start_time}", flush=True)

    eligibility, source_mice, n_input_files = discover_tissues()
    eligibility_path = RESULTS / "followup-hyperfunction-v2-arm-b-eligibility.csv"
    eligibility.to_csv(eligibility_path, index=False)
    eligible = eligibility[eligibility["eligible_both"]].copy()
    print(
        f"Evaluated {len(eligibility)} tissues; {len(eligible)} eligible "
        f"for both contrasts; "
        f"{int(eligibility['floor10_both'].sum())} pass floor-10 in both",
        flush=True,
    )
    print("Source mouse sex counts by age:", flush=True)
    print(
        source_mice.drop_duplicates("mouse.id")
        .groupby(["age", "sex"], observed=True)["mouse.id"]
        .nunique()
        .to_string(),
        flush=True,
    )
    if eligible.empty:
        raise RuntimeError("No tissue is eligible for both contrasts")

    chrom_df = pd.read_csv(REF_DIR / "mouse-gene-chromosomes.csv").set_index(
        "mouse_gene_symbol"
    )
    biotypes = chrom_df["gene_biotype"].to_dict()
    chromosomes = chrom_df["chromosome_name"].to_dict()
    orthologs = pd.read_csv(REF_DIR / "orthologs-mouse-human.csv")
    if set(orthologs["orthology_type"]) != {"ortholog_one2one"}:
        raise ValueError("Ortholog table is not exclusively one-to-one")
    if orthologs["mouse_gene_symbol"].duplicated().any():
        raise ValueError("Ortholog table has duplicate mouse symbols")
    ortholog_map = dict(
        zip(orthologs["mouse_gene_symbol"], orthologs["human_gene_symbol"])
    )

    # Per-contrast accumulators.
    store = {}
    for contrast in CONTRASTS:
        label = contrast["label"]
        store[label] = {
            "de_results": {},
            "ranking_rows": [],
            "bh_rows": [],
            "used_mouse_rows": [],
            "orientation_rows": [],
            "p0_entries": [],
            "p1_entries": [],
        }

    for row in eligible.itertuples(index=False):
        tissue = row.tissue
        source_file = row.source_file
        adata = ad.read_h5ad(DATA_DIR / source_file, backed="r")
        for contrast in CONTRASTS:
            label = contrast["label"]
            ref_level = contrast["ref"]
            target_level = contrast["target"]
            ages = contrast["ages"]
            sig_prefix = "dev" if label == "dev" else "age"
            tissue_start = time.time()
            counts, metadata, n_cells = pseudobulk_tissue(adata, tissue, ages)
            result, diagnostics, normalized_means = run_de(
                counts, metadata, ref_level, target_level, sig_prefix
            )
            result.insert(0, "tissue", tissue)
            store[label]["de_results"][tissue] = result
            unit_path = (
                RESULTS
                / f"followup-hyperfunction-v2-arm-b-{label}-de_{safe_tissue_name(tissue)}.csv"
            )
            result.to_csv(unit_path)
            for mouse_id, mouse in metadata.iterrows():
                store[label]["used_mouse_rows"].append(
                    {
                        "mouse.id": mouse_id,
                        "age": str(mouse["age_group"]),
                        "sex": str(mouse["sex"]),
                        "tissue": tissue,
                    }
                )
            n_p0 = int(result[f"P0_{sig_prefix}_significant"].sum())
            n_p1_before = int(result[f"P1_{sig_prefix}_significant_before_filters"].sum())
            store[label]["ranking_rows"].append(
                {
                    "tissue": tissue,
                    "n_mice_total": len(metadata),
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
            for gene, means in normalized_means.items():
                if gene not in result.index:
                    continue
                lfc = float(result.loc[gene, "log2FC"])
                if not np.isfinite(lfc) or lfc == 0:
                    continue
                unadjusted_lfc = float(
                    np.log2((means[target_level] + 1e-12) / (means[ref_level] + 1e-12))
                )
                store[label]["orientation_rows"].append(
                    {
                        "tissue": tissue,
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
            sig_p0 = result[result[f"P0_{sig_prefix}_significant"]]
            for gene, gene_row in sig_p0.iterrows():
                store[label]["p0_entries"].append(
                    {
                        "tissue": tissue,
                        "mouse_gene_symbol": gene,
                        "log2FC": gene_row["log2FC"],
                        "FDR": gene_row["FDR"],
                        "pvalue": gene_row["pvalue"],
                    }
                )
            if getattr(row, f"floor10_eligible_{label}"):
                sig_p1 = result[result[f"P1_{sig_prefix}_significant_before_filters"]]
                for gene, gene_row in sig_p1.iterrows():
                    if load_bulk_clean(gene, tissue, biotypes):
                        store[label]["p1_entries"].append(
                            {
                                "tissue": tissue,
                                "mouse_gene_symbol": gene,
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
        "n_input_files": n_input_files,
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
            RESULTS / f"followup-hyperfunction-v2-arm-b-{label}-tissue-ranking.csv",
            index=False,
        )
        bh_check = pd.DataFrame(data["bh_rows"])
        bh_check.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-b-{label}-bh-check.csv",
            index=False,
        )
        p0 = aggregate_genes(
            data["p0_entries"], "FDR", ortholog_map, biotypes, chromosomes
        )
        p1 = aggregate_genes(
            data["p1_entries"], "FDR_uniform", ortholog_map, biotypes, chromosomes
        )
        p0.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-b-{label}-p0-genes.csv",
            index=False,
        )
        p1.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-b-{label}-p1-genes.csv",
            index=False,
        )
        orientation = pd.DataFrame(data["orientation_rows"])
        orientation.to_csv(
            RESULTS / f"followup-hyperfunction-v2-arm-b-{label}-orientation-check.csv",
            index=False,
        )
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
        p0_counts = direction_counts(p0)
        p1_counts = direction_counts(p1)
        p0_human = direction_counts(p0.dropna(subset=["human_ortholog"]))
        p1_human = direction_counts(p1.dropna(subset=["human_ortholog"]))
        max_bh = float(bh_check["bh_max_abs_discrepancy"].max())
        bh_pass = bool(bh_check["bh_pass"].all())
        used_mice = pd.DataFrame(data["used_mouse_rows"]).drop_duplicates("mouse.id")
        source_unique = source_mice.drop_duplicates("mouse.id")
        summary[f"{label}_p0_total"] = p0_counts["total"]
        summary[f"{label}_p0_up"] = p0_counts["up"]
        summary[f"{label}_p0_down"] = p0_counts["down"]
        summary[f"{label}_p0_human_mapped_total"] = p0_human["total"]
        summary[f"{label}_p1_total"] = p1_counts["total"]
        summary[f"{label}_p1_up"] = p1_counts["up"]
        summary[f"{label}_p1_down"] = p1_counts["down"]
        summary[f"{label}_p1_human_mapped_total"] = p1_human["total"]
        summary[f"{label}_bh_recomputation_pass"] = bh_pass
        summary[f"{label}_bh_max_abs_discrepancy"] = max_bh
        summary[f"{label}_top_tissue"] = ranking.iloc[0]["tissue"]
        for age in contrast["ages"]:
            summary[f"{label}_used_{age}_female_mice"] = int(
                ((used_mice["age"] == age) & (used_mice["sex"] == "female")).sum()
            )
            summary[f"{label}_used_{age}_male_mice"] = int(
                ((used_mice["age"] == age) & (used_mice["sex"] == "male")).sum()
            )
        if not bh_pass:
            raise AssertionError(
                f"BH recomputation mismatch ({label}): max difference {max_bh}"
            )

    summary["derivation_end_utc"] = utc_now()
    summary["derivation_duration_s"] = time.time() - start_clock
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-b-summary.csv", index=False
    )
    print(f"Arm B bulk derivation finished {summary['derivation_end_utc']}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
