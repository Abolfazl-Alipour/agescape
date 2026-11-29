#!/usr/bin/env python3
"""
Feasibility probe for hyperfunction v2, Arms B and C.

This script does no differential expression. It only inspects metadata and
counts, so the Arm C species decision and the mouse Arm B tissue list are
fixed before any DE result is computed.

Age-group definitions (pre-specified here, before any DE):
- Mouse bulk (Arm B): developmental 3m vs 18m, aging 18m vs 30m.
- Human Yazar blood: young 20 to 39 years, mature 40 to 59 years,
  old 60 years and older. Donors younger than 20 are excluded.
- Human GTEx bulk: young 20 to 29, mature 40 to 49 plus 50 to 59,
  old 70 to 79. Donors aged 30 to 39 and 60 to 69 are excluded as
  intermediate bins, so the three groups are separated.
- Fly AFCA: young is the youngest age present, mature is 30 days when
  present (otherwise the middle age), old is the oldest age present.
  The inferential unit is the AFCA sample (a pool of flies), never the
  cell. Ages are read from the data, not assumed.
- Worm Gao atlas: young day 1, mature day 6, old day 14. Day 12 is
  excluded as intermediate. Donor and age come from orig.ident, as in
  the repo's Gao worm work (donor N2D1 is day 1, N2D6 day 6, N2D12
  day 12, N2D14 day 14). The unit is the tissue column.

Eligibility rule, applied the same way in every arm: at least 3 donors
(or samples, or mice) and at least 50 cells on both sides of a contrast,
and the floor-10 rule (at least 3 donors or samples per age group each
contributing at least 10 cells). A unit qualifies for the v2 comparison
only when it is eligible for BOTH contrasts.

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

import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

RESULTS = REPO / "results"
RESULTS.mkdir(exist_ok=True)
DATA_ROOT = Path("/home/reza/projects/agescape-revision-data")
MODEL = "Muse Spark"

MIN_DONORS = 3
MIN_CELLS = 50
FLOOR10_CELLS = 10

set_seeds(42)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def load_group_counts(obs, group_col, donor_col, celltype_col=None):
    """Per age group: donors, cells, donors with at least 10 cells.

    Returns a dict keyed by age group with (n_donors, n_cells,
    n_donors_ge10). When celltype_col is given, the counts are computed
    within one cell type; otherwise they are computed over all cells.
    """
    out = {}
    for group, df in obs.groupby(group_col, observed=True):
        donors = df[donor_col].astype(str)
        n_cells = len(df)
        n_donors = donors.nunique()
        per_donor = donors.value_counts()
        out[str(group)] = {
            "n_donors": int(n_donors),
            "n_cells": int(n_cells),
            "n_donors_ge10": int((per_donor >= FLOOR10_CELLS).sum()),
        }
    return out


def load_eligible_both(counts_by_group, group_a, group_b):
    """True when both age groups meet the donor, cell, and floor-10 rules."""

    def load_ok(group):
        c = counts_by_group.get(str(group))
        if c is None:
            return False
        return (
            c["n_donors"] >= MIN_DONORS
            and c["n_cells"] >= MIN_CELLS
            and c["n_donors_ge10"] >= MIN_DONORS
        )

    return bool(load_ok(group_a) and load_ok(group_b))


def probe_mouse_bulk(rows):
    import anndata as ad

    print("Probing mouse Arm B bulk tissues (TMS)...", flush=True)
    paths = sorted((REPO / "data" / "interim").glob("m1-qc-cleaned-*.h5ad"))
    if not paths:
        rows.append({"dataset": "mouse_bulk", "error": "no TMS h5ad inputs found"})
        return
    for path in paths:
        tissue = path.name.replace("m1-qc-cleaned-", "").replace(".h5ad", "")
        try:
            adata = ad.read_h5ad(path, backed="r")
            obs = adata.obs
            required = {"age", "mouse.id"}
            missing = required.difference(obs.columns)
            if missing:
                rows.append(
                    {"dataset": "mouse_bulk", "unit": tissue,
                     "error": f"missing obs columns {sorted(missing)}"}
                )
                adata.file.close()
                continue
            sub = obs[obs["age"].isin(["3m", "18m", "30m"])].copy()
            counts = load_group_counts(sub, "age", "mouse.id")
            dev_ok = load_eligible_both(counts, "3m", "18m")
            age_ok = load_eligible_both(counts, "18m", "30m")
            row = {
                "dataset": "mouse_bulk",
                "unit": tissue,
                "young_group": "3m",
                "mature_group": "18m",
                "old_group": "30m",
                "eligible_dev_3m_vs_18m": dev_ok,
                "eligible_age_18m_vs_30m": age_ok,
                "eligible_both": bool(dev_ok and age_ok),
            }
            for age in ("3m", "18m", "30m"):
                c = counts.get(age, {"n_donors": 0, "n_cells": 0, "n_donors_ge10": 0})
                row[f"n_mice_{age}"] = c["n_donors"]
                row[f"n_cells_{age}"] = c["n_cells"]
                row[f"n_mice_ge10_{age}"] = c["n_donors_ge10"]
            rows.append(row)
            adata.file.close()
        except Exception as exc:  # keep the other datasets probing
            rows.append({"dataset": "mouse_bulk", "unit": tissue, "error": repr(exc)})
    print("Mouse bulk probe done.", flush=True)


def probe_yazar(rows):
    import anndata as ad

    print("Probing human Yazar blood...", flush=True)
    h5ad = DATA_ROOT / "tmp_organs" / "hcata" / "yazar_1e44db10.h5ad"
    donor_csv = RESULTS / "followup-hcata-yazar-donors.csv"
    if not h5ad.exists():
        rows.append({"dataset": "human_yazar", "error": f"missing {h5ad}"})
        return
    if not donor_csv.exists():
        rows.append({"dataset": "human_yazar", "error": f"missing {donor_csv}"})
        return
    try:
        donors = pd.read_csv(donor_csv)
        donors["donor_id"] = donors["donor_id"].astype(str)
        donors["age_group"] = pd.cut(
            donors["age_years"].astype(float),
            bins=[-np.inf, 20, 40, 60, np.inf],
            labels=["lt20", "young_20_39", "mature_40_59", "old_60plus"],
            right=False,
        ).astype(str)
        adata = ad.read_h5ad(h5ad, backed="r")
        obs = adata.obs.copy()
        print(f"Yazar obs columns: {sorted(obs.columns.tolist())}", flush=True)
        print(f"Yazar obs rows: {len(obs)}", flush=True)
        donor_col = None
        for candidate in ("donor_id", "donor", "sample", "sample_id"):
            if candidate in obs.columns:
                donor_col = candidate
                break
        celltype_col = None
        for candidate in (
            "cell_type", "final_cell_type", "annotation", "cluster",
            "celltype", "CellType", "cell_type_label",
        ):
            if candidate in obs.columns:
                celltype_col = candidate
                break
        if donor_col is None or celltype_col is None:
            rows.append(
                {
                    "dataset": "human_yazar",
                    "error": (
                        f"donor_col={donor_col} celltype_col={celltype_col} "
                        f"obs_columns={sorted(obs.columns.tolist())}"
                    ),
                }
            )
            adata.file.close()
            return
        obs["donor_id"] = obs[donor_col].astype(str)
        obs = obs.merge(
            donors[["donor_id", "age_group", "sex"]],
            on="donor_id", how="left", validate="many_to_one",
        )
        n_unmatched = int(obs["age_group"].isna().sum())
        print(f"Yazar cells without donor age: {n_unmatched}", flush=True)
        obs = obs[obs["age_group"].notna()].copy()
        for cell_type, part in obs.groupby(celltype_col, observed=True):
            counts = load_group_counts(part, "age_group", "donor_id")
            dev_ok = load_eligible_both(counts, "young_20_39", "mature_40_59")
            age_ok = load_eligible_both(counts, "mature_40_59", "old_60plus")
            row = {
                "dataset": "human_yazar",
                "unit": str(cell_type),
                "young_group": "young_20_39",
                "mature_group": "mature_40_59",
                "old_group": "old_60plus",
                "eligible_dev_young_vs_mature": dev_ok,
                "eligible_age_mature_vs_old": age_ok,
                "eligible_both": bool(dev_ok and age_ok),
            }
            for group in ("young_20_39", "mature_40_59", "old_60plus"):
                c = counts.get(group, {"n_donors": 0, "n_cells": 0, "n_donors_ge10": 0})
                row[f"n_donors_{group}"] = c["n_donors"]
                row[f"n_cells_{group}"] = c["n_cells"]
                row[f"n_donors_ge10_{group}"] = c["n_donors_ge10"]
            rows.append(row)
        adata.file.close()
    except Exception as exc:
        rows.append({"dataset": "human_yazar", "error": repr(exc)})
    print("Yazar probe done.", flush=True)


def probe_gtex(rows):
    print("Probing human GTEx bulk...", flush=True)
    meta_dir = DATA_ROOT / "gtex-metadata"
    subj_path = meta_dir / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"
    samp_path = meta_dir / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
    gct_path = DATA_ROOT / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz"
    mmap_path = DATA_ROOT / "tmp_organs" / "gtex_v8" / "counts_i32.mmap"
    if not subj_path.exists() or not samp_path.exists():
        rows.append(
            {"dataset": "human_gtex",
             "error": f"missing metadata subj={subj_path.exists()} samp={samp_path.exists()}"}
        )
        return
    try:
        subj = pd.read_csv(subj_path, sep="\t", dtype={"SUBJID": str, "AGE": str})
        samp = pd.read_csv(samp_path, sep="\t", low_memory=False)
        subj = subj.set_index("SUBJID")
        samp = samp[samp["SAMPID"].astype(str).str.startswith("GTEX-")].copy()
        samp["SUBJID"] = samp["SAMPID"].astype(str).str.slice(0, 10)
        samp["AGE"] = samp["SUBJID"].map(subj["AGE"])
        samp["SEX"] = samp["SUBJID"].map(subj["SEX"])
        samp = samp[samp["AGE"].notna() & samp["SMTSD"].notna()].copy()
        samp["age_group"] = samp["AGE"].map(
            {
                "20-29": "young_20_29",
                "30-39": "mid_30_39",
                "40-49": "mature_40_49",
                "50-59": "mature_50_59",
                "60-69": "mid_60_69",
                "70-79": "old_70_79",
            }
        )
        samp["v2_age_group"] = samp["AGE"].map(
            {"20-29": "young", "40-49": "mature", "50-59": "mature", "70-79": "old"}
        )
        for tissue, part in samp.groupby("SMTSD", observed=True):
            donors = part.groupby("v2_age_group")["SUBJID"].nunique()
            n_young = int(donors.get("young", 0))
            n_mature = int(donors.get("mature", 0))
            n_old = int(donors.get("old", 0))
            dev_ok = n_young >= MIN_DONORS and n_mature >= MIN_DONORS
            age_ok = n_mature >= MIN_DONORS and n_old >= MIN_DONORS
            rows.append(
                {
                    "dataset": "human_gtex",
                    "unit": str(tissue),
                    "young_group": "young_20_29",
                    "mature_group": "mature_40_49_and_50_59",
                    "old_group": "old_70_79",
                    "n_donors_young": n_young,
                    "n_donors_mature": n_mature,
                    "n_donors_old": n_old,
                    "n_samples_total": int(len(part)),
                    "eligible_dev_young_vs_mature": bool(dev_ok),
                    "eligible_age_mature_vs_old": bool(age_ok),
                    "eligible_both": bool(dev_ok and age_ok),
                    "gct_present": bool(gct_path.exists()),
                    "counts_mmap_present": bool(mmap_path.exists()),
                }
            )
    except Exception as exc:
        rows.append({"dataset": "human_gtex", "error": repr(exc)})
    print("GTEx probe done.", flush=True)


def probe_afca(rows):
    import anndata as ad

    print("Probing fly AFCA...", flush=True)
    for organ in ("head", "body"):
        path = REPO / "data" / "raw" / "afca" / f"afca-{organ}.h5ad"
        if not path.exists():
            rows.append({"dataset": "fly_afca", "unit": organ, "error": f"missing {path}"})
            continue
        try:
            adata = ad.read_h5ad(path, backed="r")
            obs = adata.obs.copy()
            print(f"AFCA {organ} obs columns: {sorted(obs.columns.tolist())}", flush=True)
            obs["sample"] = pd.Index(obs.index.astype(str)).str.split("_", n=1).str[1]
            obs["age"] = obs["age"].astype(float)
            print(f"AFCA {organ} ages: {sorted(obs['age'].unique().tolist())}", flush=True)
            print(
                f"AFCA {organ} datasets: {obs['dataset'].astype(str).unique().tolist()}",
                flush=True,
            )
            # The file also holds the original Fly Cell Atlas (FCA) cells.
            # Quantify them separately: a young group that lives only in
            # FCA while mature and old live only in AFCA would confound
            # dataset with age, so it cannot supply the young group.
            fca = obs[obs["dataset"].astype(str) == "FCA"].copy()
            if len(fca):
                fca_ages = sorted(fca["age"].unique().tolist())
                rows.append(
                    {
                        "dataset": "fly_fca_only",
                        "unit": organ,
                        "young_group": "FCA ages",
                        "n_samples_total": int(fca["sample"].nunique()),
                        "n_cells_total": int(len(fca)),
                        "ages_present": ";".join(str(a) for a in fca_ages),
                        "n_cell_types": int(fca["afca_annotation"].astype(str).nunique()),
                        "eligible_both": False,
                        "note": (
                            "FCA cells are a separate dataset from AFCA; "
                            "any young-vs-mature contrast would confound "
                            "dataset with age"
                        ),
                    }
                )
            obs = obs[obs["dataset"].astype(str) == "AFCA"].copy()
            ages = sorted(obs["age"].unique().tolist())
            if len(ages) < 3:
                rows.append(
                    {
                        "dataset": "fly_afca", "unit": organ,
                        "error": f"only {len(ages)} distinct ages: {ages}",
                    }
                )
                adata.file.close()
                continue
            young_age = ages[0]
            old_age = ages[-1]
            mature_age = 30.0 if 30.0 in ages else ages[len(ages) // 2]
            obs["age_group"] = obs["age"].map(
                {young_age: "young", mature_age: "mature", old_age: "old"}
            )
            obs = obs[obs["age_group"].notna()].copy()
            for cell_type, part in obs.groupby("afca_annotation", observed=True):
                if str(cell_type) == "unannotated":
                    continue
                counts = load_group_counts(part, "age_group", "sample")
                dev_ok = load_eligible_both(counts, "young", "mature")
                age_ok = load_eligible_both(counts, "mature", "old")
                row = {
                    "dataset": "fly_afca",
                    "unit": f"{organ}::{cell_type}",
                    "young_group": f"day_{young_age:g}",
                    "mature_group": f"day_{mature_age:g}",
                    "old_group": f"day_{old_age:g}",
                    "eligible_dev_young_vs_mature": dev_ok,
                    "eligible_age_mature_vs_old": age_ok,
                    "eligible_both": bool(dev_ok and age_ok),
                }
                for group in ("young", "mature", "old"):
                    c = counts.get(group, {"n_donors": 0, "n_cells": 0, "n_donors_ge10": 0})
                    row[f"n_samples_{group}"] = c["n_donors"]
                    row[f"n_cells_{group}"] = c["n_cells"]
                    row[f"n_samples_ge10_{group}"] = c["n_donors_ge10"]
                rows.append(row)
            adata.file.close()
        except Exception as exc:
            rows.append({"dataset": "fly_afca", "unit": organ, "error": repr(exc)})
    print("AFCA probe done.", flush=True)


def probe_worm(rows):
    import anndata as ad

    print("Probing worm Gao atlas...", flush=True)
    path = REPO / "data" / "interim" / "worm-gao-integrated.h5ad"
    if not path.exists():
        rows.append({"dataset": "worm_gao", "error": f"missing {path}"})
        return
    # Donor and age come from orig.ident, as in the repo's Gao worm work
    # (scripts/run_gao_worm_aging.py): donor N2D1 is day 1, N2D6 day 6,
    # N2D12 day 12, N2D14 day 14; R/R2 suffixes are replicate samples.
    # Age groups, pre-specified: young day 1, mature day 6, old day 14.
    # Day 12 is excluded as intermediate, as in the GTEx 60 to 69 bin.
    # The unit is the tissue column (the atlas annotates tissues, and
    # the repo's worm work uses tissue as the cell type).
    normal_samples = {
        "N2D1", "N2D1R", "N2OPD1",
        "N2D6", "N2D6R", "N2D6R2",
        "N2D12", "N2D12R", "N2D12R2",
        "N2D14", "N2D14R", "N2D14R2",
    }
    nextseq = {"N2D6R", "N2D6R2", "N2D12R", "N2D12R2", "N2D14R", "N2D14R2"}
    try:
        adata = ad.read_h5ad(path, backed="r")
        obs = adata.obs.copy()
        print(f"Worm obs columns: {sorted(obs.columns.tolist())}", flush=True)
        print(f"Worm obs rows: {len(obs)}", flush=True)
        print(f"Worm layers: {list(adata.layers.keys())}", flush=True)
        print(f"Worm X dtype: {adata.X.dtype}", flush=True)
        import scipy.sparse as sp

        sample_x = adata.X[:2000]
        if sp.issparse(sample_x):
            sample_x = sample_x.toarray()
        sample_x = np.asarray(sample_x, dtype=float)
        x_integer = bool(np.allclose(sample_x, np.rint(sample_x)))
        print(
            f"Worm X first 2000 rows: min {sample_x.min():.4g} "
            f"max {sample_x.max():.4g} integer-valued {x_integer}",
            flush=True,
        )
        if "counts" in adata.layers:
            sample_c = adata.layers["counts"][:2000]
            if sp.issparse(sample_c):
                sample_c = sample_c.toarray()
            sample_c = np.asarray(sample_c, dtype=float)
            print(
                f"Worm counts layer first 2000 rows: min {sample_c.min():.4g} "
                f"max {sample_c.max():.4g} "
                f"integer-valued {bool(np.allclose(sample_c, np.rint(sample_c)))}",
                flush=True,
            )
        obs["donor"] = obs["orig.ident"].astype(str)
        obs["age_num"] = obs["donor"].str.extract(r"D(\d+)")[0].astype(float)
        obs["platform_nextseq"] = obs["donor"].isin(nextseq).astype(float)
        obs = obs[
            obs["donor"].isin(normal_samples) & (obs["singlelet"] == True)  # noqa: E712
        ].copy()
        print(f"Worm ages: {sorted(obs['age_num'].dropna().unique().tolist())}", flush=True)
        print(
            "Worm platform by age: "
            + str(obs.groupby("age_num")["platform_nextseq"].agg(["min", "max", "mean"]).to_dict()),
            flush=True,
        )
        obs["age_group"] = obs["age_num"].map(
            {1.0: "young", 6.0: "mature", 14.0: "old"}
        )
        obs = obs[obs["age_group"].notna()].copy()
        for cell_type, part in obs.groupby("tissue", observed=True):
            if str(cell_type) == "singleton":
                continue
            counts = load_group_counts(part, "age_group", "donor")
            dev_ok = load_eligible_both(counts, "young", "mature")
            age_ok = load_eligible_both(counts, "mature", "old")
            row = {
                "dataset": "worm_gao",
                "unit": str(cell_type),
                "young_group": "day_1",
                "mature_group": "day_6",
                "old_group": "day_14",
                "eligible_dev_young_vs_mature": dev_ok,
                "eligible_age_mature_vs_old": age_ok,
                "eligible_both": bool(dev_ok and age_ok),
                "x_integer_valued_sample": x_integer,
                "counts_layer_present": bool("counts" in adata.layers),
            }
            for group in ("young", "mature", "old"):
                c = counts.get(group, {"n_donors": 0, "n_cells": 0, "n_donors_ge10": 0})
                row[f"n_samples_{group}"] = c["n_donors"]
                row[f"n_cells_{group}"] = c["n_cells"]
                row[f"n_samples_ge10_{group}"] = c["n_donors_ge10"]
            rows.append(row)
        adata.file.close()
    except Exception as exc:
        rows.append({"dataset": "worm_gao", "error": repr(exc)})
    print("Worm probe done.", flush=True)


def main():
    start_time = utc_now()
    start_clock = time.time()
    print(f"Hyperfunction v2 feasibility probe started {start_time}", flush=True)
    rows = []
    probe_mouse_bulk(rows)
    probe_yazar(rows)
    probe_gtex(rows)
    probe_afca(rows)
    probe_worm(rows)
    frame = pd.DataFrame(rows)
    out_path = RESULTS / "followup-hyperfunction-v2-feasibility.csv"
    frame.to_csv(out_path, index=False)
    print(f"Wrote {out_path} ({len(frame)} rows)", flush=True)
    for dataset, part in frame.groupby("dataset", sort=True):
        if "error" in part.columns and part["error"].notna().any():
            print(f"{dataset}: ERRORS:", flush=True)
            print(part.loc[part["error"].notna(), ["unit", "error"]].to_string(index=False), flush=True)
        ok = part[part.get("eligible_both", False) == True]  # noqa: E712
        print(
            f"{dataset}: {len(part)} units probed, "
            f"{len(ok)} eligible for both contrasts",
            flush=True,
        )
        if len(ok):
            print(ok["unit"].tolist(), flush=True)
    print(f"Feasibility probe finished in {time.time() - start_clock:.1f}s", flush=True)


if __name__ == "__main__":
    main()
