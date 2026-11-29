#!/usr/bin/env python3
"""Run the mTOR trajectory test on every qualifying unit (Phase 2).

One shared scoring method (scripts/mtor_scoring.py) is used by every
arm. Each arm writes results/mtor-scores-<arm>.csv with one row per
donor (or pool) and cell type. Statistics and verdicts are computed
separately by scripts/run_mtor_stats.py from those score tables.

Usage: python -m scripts.run_mtor_trajectory --arm gao
       python -m scripts.run_mtor_trajectory --arm all
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from scripts import mtor_scoring as ms

RESULTS = ms.RESULTS
DATA_ROOT = ms.DATA_ROOT
RDS = REPO / "data" / "external" / "dlpfc-atlas" / "lifespan_pseudobulk.rds"
RDS_MD5 = "aef628e7bc2e5134b790d98c6f57ec48"
AGE_RE = re.compile(r"(\d+)-year-old")


def utc_now() -> str:
    from datetime import datetime, timezone

    return datetime.now(timezone.utc).isoformat()


def md5sum(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finish_arm(frame: pd.DataFrame, arm: str, info: dict) -> pd.DataFrame:
    frame = frame.sort_values(["cell_type", "age_bin", "donor_id"]).reset_index(drop=True)
    out = RESULTS / f"mtor-scores-{arm}.csv"
    frame.to_csv(out, index=False)
    print(f"[{arm}] wrote {out} ({len(frame)} rows)", flush=True)
    print(f"[{arm}] info: {info}", flush=True)
    return frame


def run_gao() -> pd.DataFrame:
    import h5py

    t0 = time.time()
    donors = pd.read_csv(RESULTS / "followup-organ-17-heart-gao-donors.csv")
    inc = donors[donors["included_primary"] == True].copy()  # noqa: E712
    assert len(inc) == 117, f"expected 117 Gao donors, got {len(inc)}"
    inc["age_years"] = inc["age_num"].astype(float)
    inc["donor_id"] = inc["donor_id"].astype(str)
    donor_meta = inc.set_index("donor_id")
    path = DATA_ROOT / "tmp_organs" / "organ17_gao_heart" / "GSE290367_integrated_RNA_adata.h5ad"
    sets = ms.load_human_sets()
    with h5py.File(path, "r") as handle:
        symbols = ms.read_var_symbols(handle).astype(str)
        obs_donor = ms.read_obs_column(handle["obs"], "donor_id").astype(str)
        obs_ct = ms.read_obs_column(handle["obs"], "final_cell_type").astype(str)
        obs_study = ms.read_obs_column(handle["obs"], "study").astype(str)
    set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
    donor_levels = sorted(donor_meta.index.tolist())
    donor_map = {d: i for i, d in enumerate(donor_levels)}
    ct_levels = sorted(set(obs_ct.tolist()))
    ct_map = {c: i for i, c in enumerate(ct_levels)}
    donor_codes = np.array([donor_map.get(d, -1) for d in obs_donor], dtype=np.int64)
    keep = donor_codes >= 0
    donor_codes = np.where(keep, donor_codes, 0)
    cell_codes = np.array([ct_map[c] for c in obs_ct], dtype=np.int64)
    rows, info = ms.score_counts_h5ad(
        path, "layers/counts", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union)
    )
    rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
    rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
    rows["cell_type"] = [ct_levels[i] for i in rows["cell_code"]]
    rows["cohort"] = "Gao_heart"
    rows["dataset"] = "Gao heart (GSE290367)"
    rows["age"] = rows["donor_id"].map(donor_meta["age_years"])
    rows["age_unit"] = "years"
    rows["sex"] = rows["donor_id"].map(donor_meta["sex"])
    rows["study"] = rows["donor_id"].map(donor_meta["study"])
    rows["age_bin"] = rows["age"].map(ms.age_bin_human)
    rows["covariate"] = rows["study"]
    keep_cols = ["cohort", "dataset", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "study", "covariate", "n_cells"]
    keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
    info.update({"n_human_genes": n_human, "n_genes_scored": n_scored, "minutes": round((time.time() - t0) / 60, 1)})
    return finish_arm(rows[keep_cols], "gao", info)


def run_yazar() -> pd.DataFrame:
    t0 = time.time()
    donors = pd.read_csv(RESULTS / "followup-hcata-yazar-donors.csv")
    donors["donor_id"] = donors["donor_id"].astype(str)
    assert len(donors) == 981, f"expected 981 Yazar donors, got {len(donors)}"
    donor_meta = donors.set_index("donor_id")
    path = DATA_ROOT / "tmp_organs" / "hcata" / "yazar_1e44db10.h5ad"
    sets = ms.load_human_sets()
    with h5py.File(path, "r") as handle:
        symbols = ms.read_var_symbols(handle).astype(str)
        obs = {
            c: ms.read_obs_column(handle["obs"], c)
            for c in ("donor_id", "cell_type", "disease", "assay", "suspension_type", "development_stage", "pool_number")
        }
    obs_donor = obs["donor_id"].astype(str)
    obs_ct = obs["cell_type"].astype(str)
    doublet_label = "peripheral blood mononuclear cell"
    n_doublet = int((obs["cell_type"].astype(str) == doublet_label).sum())
    keep = (
        (obs["disease"].astype(str) == "normal")
        & (obs["assay"].astype(str) == "10x 3' v2")
        & (obs["suspension_type"].astype(str) == "cell")
        & (pd.Series(obs["development_stage"].astype(str)).str.endswith("-year-old stage").to_numpy())
        & (obs["cell_type"].astype(str) != doublet_label)
    )
    print(f"[yazar] cells kept: {int(keep.sum())} of {len(keep)}; excluded {n_doublet} doublet-label cells", flush=True)
    set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
    donor_levels = sorted(donor_meta.index.tolist())
    donor_map = {d: i for i, d in enumerate(donor_levels)}
    ct_levels = sorted(set(obs_ct[keep].tolist()))
    ct_map = {c: i for i, c in enumerate(ct_levels)}
    donor_codes = np.array([donor_map.get(d, -1) for d in obs_donor], dtype=np.int64)
    keep = keep & (donor_codes >= 0)
    donor_codes = np.where(keep, donor_codes, 0)
    cell_codes = np.array([ct_map.get(c, -1) for c in obs_ct], dtype=np.int64)
    cell_codes = np.where(keep, cell_codes, 0)
    rows, info = ms.score_counts_h5ad(
        path, "X", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union)
    )
    rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
    rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
    rows["cell_type"] = [ct_levels[i] for i in rows["cell_code"]]
    rows["cohort"] = "Yazar_blood"
    rows["dataset"] = "Yazar blood OneK1K"
    rows["age"] = rows["donor_id"].map(donor_meta["age_years"]).astype(float)
    rows["age_unit"] = "years"
    rows["sex"] = rows["donor_id"].map(donor_meta["sex"])
    rows["pool_number"] = rows["donor_id"].map(donor_meta["pool_number"])
    rows["age_bin"] = rows["age"].map(ms.age_bin_human)
    rows["covariate"] = rows["pool_number"].astype(str)
    keep_cols = ["cohort", "dataset", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "pool_number", "covariate", "n_cells"]
    keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
    info.update({"n_human_genes": n_human, "n_genes_scored": n_scored, "minutes": round((time.time() - t0) / 60, 1)})
    return finish_arm(rows[keep_cols], "yazar", info)


def run_psychad() -> pd.DataFrame:
    import rdata
    import scipy.sparse as sp

    t0 = time.time()
    digest = md5sum(RDS)
    assert digest == RDS_MD5, f"PsychAD MD5 mismatch: {digest}"
    print(f"[psychad] MD5 verified {digest}", flush=True)
    obj = rdata.read_rds(str(RDS))
    cd = obj.colData
    meta = {name: np.asarray(cd.listData[name]).ravel() for name in ("Age", "Sex", "Brain_bank", "Control")}
    age = meta["Age"].astype(float)
    sex = np.array([str(s) for s in meta["Sex"]])
    bank = np.array([str(s) for s in meta["Brain_bank"]])
    control = meta["Control"].astype(int)
    donor_ids = [str(s) for s in np.asarray(obj.assays.data.listData["Astro"].Dimnames[1]).ravel()]
    assert len(donor_ids) == 284 and len(set(donor_ids)) == 284, (
        f"PsychAD donor ids from assay column names: {len(donor_ids)} rows, {len(set(donor_ids))} unique"
    )
    sets = ms.load_human_sets()
    units = list(obj.assays.data.listData.keys())
    all_rows = []
    coverage: dict[str, dict[str, int]] = {}
    for unit in units:
        source = obj.assays.data.listData[unit]
        unit_donors = [str(s) for s in np.asarray(source.Dimnames[1]).ravel()]
        assert unit_donors == donor_ids, f"PsychAD assay {unit} donor order differs from Astro"
        genes = np.array([str(g) for g in source.Dimnames[0]])
        matrix = sp.csc_matrix(
            (np.asarray(source.x), np.asarray(source.i), np.asarray(source.p)), shape=tuple(source.Dim)
        )
        set_groups, n_human, n_scored, union = ms.build_set_indices(list(genes), sets)
        coverage[unit] = n_scored
        library = np.asarray(matrix.sum(axis=0)).ravel()
        present = library > 0
        sub = matrix[union, :].toarray().astype(np.float64)
        sub = np.log1p(sub * (1e6 / np.where(library > 0, library, 1.0))[None, :])
        local_lookup = {int(g): i for i, g in enumerate(union)}
        scores = ms.score_from_pseudobulk(sub, set_groups, local_lookup)
        raw = matrix[union, :].toarray() > 0
        frame = pd.DataFrame({"donor_id": donor_ids, "cell_type": unit})
        frame["cohort"] = "PsychAD_DLPFC"
        frame["dataset"] = "PsychAD DLPFC Lifespan Atlas"
        frame["age"] = age
        frame["age_unit"] = "years"
        frame["sex"] = sex
        frame["brain_bank"] = bank
        frame["control"] = control
        frame["age_bin"] = pd.Series(age).map(ms.age_bin_human).to_numpy()
        frame["covariate"] = bank
        frame["n_cells"] = np.nan
        frame["library"] = library
        frame["present"] = present
        for name, values in scores.items():
            frame[f"score_{name}"] = values
            groups = set_groups[name]
            if groups:
                import scipy.sparse as _sp

                n_union = len(union)
                ind = _sp.lil_matrix((n_union, len(groups)), dtype=float)
                for gi, group in enumerate(groups):
                    for g in group:
                        ind[local_lookup[g], gi] = 1.0
                group_det = (raw.astype(float).T @ ind.tocsr()) > 0
                frame[f"n_genes_detected_{name}"] = np.asarray(group_det.sum(axis=1)).ravel().astype(int)
            else:
                frame[f"n_genes_detected_{name}"] = 0
        all_rows.append(frame)
        print(f"[psychad] {unit}: {int(present.sum())} donors with counts", flush=True)
    rows = pd.concat(all_rows, ignore_index=True)
    info = {"n_donors": 284, "n_controls": int((control == 1).sum()), "n_units": len(units), "coverage": coverage,
            "minutes": round((time.time() - t0) / 60, 1)}
    return finish_arm(rows, "psychad", info)


def _score_m9_cohort(cohort: str, path: Path) -> pd.DataFrame:
    """Score one M9 CELLxGENE brain cohort (HBCC or MSSM)."""
    import h5py

    t0 = time.time()
    sets = ms.load_human_sets()
    with h5py.File(path, "r") as handle:
        symbols = ms.read_var_symbols(handle).astype(str)
        obs_donor = ms.read_obs_column(handle["obs"], "donor_id").astype(str)
        obs_ct = ms.read_obs_column(handle["obs"], "cell_type").astype(str)
        obs_stage = ms.read_obs_column(handle["obs"], "development_stage").astype(str)
        obs_disease = ms.read_obs_column(handle["obs"], "disease").astype(str)
        obs_sex = ms.read_obs_column(handle["obs"], "sex").astype(str)
        obs_primary = np.asarray(handle["obs"]["is_primary_data"][:]).astype(bool)
    age = pd.Series(obs_stage).str.extract(AGE_RE)[0].to_numpy(float)
    keep = obs_primary & (obs_disease == "normal") & np.isfinite(age) & (age >= 20) & (obs_ct != "unknown")
    donor_meta = pd.DataFrame({"donor_id": obs_donor, "age": age, "sex": obs_sex})[keep].drop_duplicates("donor_id")
    donor_levels = sorted(donor_meta["donor_id"].tolist())
    donor_map = {d: i for i, d in enumerate(donor_levels)}
    ct_levels = sorted(set(obs_ct[keep].tolist()))
    ct_map = {c: i for i, c in enumerate(ct_levels)}
    donor_codes = np.array([donor_map.get(d, -1) for d in obs_donor], dtype=np.int64)
    keep = keep & (donor_codes >= 0)
    donor_codes = np.where(keep, donor_codes, 0)
    cell_codes = np.array([ct_map.get(c, -1) for c in obs_ct], dtype=np.int64)
    cell_codes = np.where(keep, cell_codes, 0)
    set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
    rows, info = ms.score_counts_h5ad(
        path, "X", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union)
    )
    rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
    meta = donor_meta.set_index("donor_id")
    rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
    rows["cell_type"] = [ct_levels[i] for i in rows["cell_code"]]
    rows["cohort"] = cohort
    rows["dataset"] = f"{cohort} DLPFC (M9 CELLxGENE)"
    rows["age"] = rows["donor_id"].map(meta["age"]).astype(float)
    rows["age_unit"] = "years"
    rows["sex"] = rows["donor_id"].map(meta["sex"])
    rows["age_bin"] = rows["age"].map(ms.age_bin_human)
    rows["covariate"] = ""
    keep_cols = ["cohort", "dataset", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "covariate", "n_cells"]
    keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
    info.update({"n_human_genes": n_human, "n_genes_scored": n_scored, "minutes": round((time.time() - t0) / 60, 1)})
    return rows[keep_cols], info


def run_hbcc() -> pd.DataFrame:
    path = DATA_ROOT / "human-h5ads" / "5c97eeeb-7e52-44b3-b010-b832b1f5424c.h5ad"
    rows, info = _score_m9_cohort("HBCC_DLPFC", path)
    return finish_arm(rows, "hbcc", info)


def run_mssm() -> pd.DataFrame:
    path = DATA_ROOT / "mssm.h5ad"
    rows, info = _score_m9_cohort("MSSM_DLPFC", path)
    return finish_arm(rows, "mssm", info)


TMS_FILES = {
    "Bladder": "m1-qc-cleaned-Bladder.h5ad",
    "Heart_and_Aorta": "m1-qc-cleaned-Heart_and_Aorta.h5ad",
    "Kidney": "m1-qc-cleaned-Kidney.h5ad",
    "Limb_Muscle": "m1-qc-cleaned-Limb_Muscle.h5ad",
    "Liver": "m1-qc-cleaned-Liver.h5ad",
    "Lung": "m1-qc-cleaned-Lung.h5ad",
    "Marrow": "m1-qc-cleaned-Marrow.h5ad",
    "Spleen": "m1-qc-cleaned-Spleen.h5ad",
}


def run_tms() -> pd.DataFrame:
    t0 = time.time()
    sets = ms.load_mouse_sets()
    all_rows = []
    info: dict[str, object] = {}
    for tissue, fname in TMS_FILES.items():
        path = REPO / "data" / "interim" / fname
        with h5py.File(path, "r") as handle:
            symbols = ms.read_var_symbols(handle).astype(str)
            obs_mouse = ms.read_obs_column(handle["obs"], "mouse.id").astype(str)
            obs_age = ms.read_obs_column(handle["obs"], "age").astype(str)
            obs_sex = ms.read_obs_column(handle["obs"], "sex").astype(str)
            obs_ct = ms.read_obs_column(handle["obs"], "cell_ontology_class").astype(str)
        age_months = pd.Series(obs_age).str.replace("m", "", regex=False).astype(float).to_numpy()
        donor_levels = sorted(set(obs_mouse.tolist()))
        donor_map = {d: i for i, d in enumerate(donor_levels)}
        ct_levels = sorted(set(obs_ct.tolist()))
        ct_map = {c: i for i, c in enumerate(ct_levels)}
        donor_codes = np.array([donor_map[d] for d in obs_mouse], dtype=np.int64)
        cell_codes = np.array([ct_map[c] for c in obs_ct], dtype=np.int64)
        keep = np.ones(len(obs_mouse), dtype=bool)
        set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
        rows, _ = ms.score_counts_h5ad(
            path, "X", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union)
        )
        pooled, _ = ms.score_counts_h5ad(
            path, "X", symbols, donor_codes, np.zeros(len(obs_mouse), dtype=np.int64),
            keep, set_groups, np.array(union),
        )
        pooled["cell_code"] = -1
        rows = pd.concat([rows, pooled], ignore_index=True)
        rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
        meta = pd.DataFrame({"donor_id": obs_mouse, "age": age_months, "sex": obs_sex}).drop_duplicates("donor_id")
        meta = meta.set_index("donor_id")
        rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
        rows["cell_type"] = ["All_cells" if c == -1 else ct_levels[c] for c in rows["cell_code"]]
        rows["cohort"] = f"TMS_{tissue}"
        rows["dataset"] = "Tabula Muris Senis droplet"
        rows["age"] = rows["donor_id"].map(meta["age"]).astype(float)
        rows["age_unit"] = "months"
        rows["sex"] = rows["donor_id"].map(meta["sex"])
        rows["age_bin"] = rows["age"].map(lambda a: {3.0: "young", 18.0: "mature", 30.0: "old"}.get(a, "other"))
        rows["covariate"] = rows["sex"]
        info[tissue] = {"n_donors": len(donor_levels), "n_genes_scored": n_scored}
        keep_cols = ["cohort", "dataset", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "covariate", "n_cells"]
        keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
        all_rows.append(rows[keep_cols])
        print(f"[tms] {tissue}: {len(donor_levels)} mice, {len(rows)} donor-cell-type rows", flush=True)
    frame = pd.concat(all_rows, ignore_index=True)
    info["minutes"] = round((time.time() - t0) / 60, 1)
    return finish_arm(frame, "tms", info)


WORM_NORMAL = {
    "N2D1", "N2D1R", "N2OPD1",
    "N2D6", "N2D6R", "N2D6R2",
    "N2D12", "N2D12R", "N2D12R2",
    "N2D14", "N2D14R", "N2D14R2",
}
WORM_NEXTSEQ = {"N2D6R", "N2D6R2", "N2D12R", "N2D12R2", "N2D14R", "N2D14R2"}


def run_worm() -> pd.DataFrame:
    t0 = time.time()
    path = REPO / "data" / "interim" / "worm-gao-integrated.h5ad"
    sets = ms.load_worm_sets()
    with h5py.File(path, "r") as handle:
        symbols = ms.read_var_symbols(handle).astype(str)
        obs_pool = ms.read_obs_column(handle["obs"], "orig.ident").astype(str)
        obs_ct = ms.read_obs_column(handle["obs"], "tissue").astype(str)
        singlelet_raw = ms.read_obs_column(handle["obs"], "singlelet")
        singlelet = np.array([str(v).lower() in ("true", "1", "t") for v in singlelet_raw], dtype=bool)
    keep = np.array([p in WORM_NORMAL for p in obs_pool]) & singlelet & (obs_ct != "singleton")
    print(f"[worm] cells kept: {int(keep.sum())} of {len(keep)}", flush=True)
    set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
    donor_levels = sorted(WORM_NORMAL)
    donor_map = {d: i for i, d in enumerate(donor_levels)}
    ct_levels = sorted(set(obs_ct[keep].tolist()))
    ct_map = {c: i for i, c in enumerate(ct_levels)}
    donor_codes = np.array([donor_map.get(d, -1) for d in obs_pool], dtype=np.int64)
    keep = keep & (donor_codes >= 0)
    donor_codes = np.where(keep, donor_codes, 0)
    cell_codes = np.array([ct_map.get(c, -1) for c in obs_ct], dtype=np.int64)
    cell_codes = np.where(keep, cell_codes, 0)
    rows, info = ms.score_counts_h5ad(
        path, "X", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union)
    )
    rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
    rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
    rows["cell_type"] = [ct_levels[i] for i in rows["cell_code"]]
    rows["cohort"] = "Worm_Gao"
    rows["dataset"] = "Gao worm atlas GSE229022"
    rows["age"] = rows["donor_id"].str.extract(r"D(\d+)")[0].astype(float)
    rows["age_unit"] = "days"
    rows["sex"] = "hermaphrodite"
    rows["platform_nextseq"] = rows["donor_id"].isin(WORM_NEXTSEQ).astype(int)
    rows["age_bin"] = rows["age"].map(lambda a: {1.0: "young", 6.0: "mature", 14.0: "old", 12.0: "extra_day12"}.get(a, "other"))
    rows["covariate"] = rows["platform_nextseq"].astype(str)
    keep_cols = ["cohort", "dataset", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "platform_nextseq", "covariate", "n_cells"]
    keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
    info.update({"n_human_genes": n_human, "n_genes_scored": n_scored, "minutes": round((time.time() - t0) / 60, 1)})
    return finish_arm(rows[keep_cols], "worm", info)


def run_fly() -> pd.DataFrame:
    t0 = time.time()
    sets = ms.load_fly_sets()
    all_rows = []
    info: dict[str, object] = {}
    for organ in ("head", "body"):
        path = REPO / "data" / "raw" / "afca" / f"afca-{organ}.h5ad"
        with h5py.File(path, "r") as handle:
            symbols = ms.read_var_symbols(handle).astype(str)
            obs_dataset = ms.read_obs_categories(handle["obs"], "dataset").astype(str)
            obs_age = ms.read_obs_categories(handle["obs"], "age").astype(str)
            obs_sex = ms.read_obs_categories(handle["obs"], "sex").astype(str)
            obs_ct = ms.read_obs_categories(handle["obs"], "afca_annotation").astype(str)
            obs_index = ms.read_obs_column(handle["obs"], "_index").astype(str)
        sample = pd.Index(obs_index).str.split("_", n=1).str[1].to_numpy()
        keep = (obs_dataset == "AFCA") & (obs_ct != "unannotated")
        print(f"[fly] {organ} cells kept: {int(keep.sum())} of {len(keep)}", flush=True)
        set_groups, n_human, n_scored, union = ms.build_set_indices(list(symbols), sets)
        donor_levels = sorted(set(sample[keep].tolist()))
        donor_map = {d: i for i, d in enumerate(donor_levels)}
        ct_levels = sorted(set(obs_ct[keep].tolist()))
        ct_map = {c: i for i, c in enumerate(ct_levels)}
        donor_codes = np.array([donor_map.get(d, -1) for d in sample], dtype=np.int64)
        keep = keep & (donor_codes >= 0)
        donor_codes = np.where(keep, donor_codes, 0)
        cell_codes = np.array([ct_map.get(c, -1) for c in obs_ct], dtype=np.int64)
        cell_codes = np.where(keep, cell_codes, 0)
        rows, _ = ms.score_counts_h5ad(
            path, "X", symbols, donor_codes, cell_codes, keep, set_groups, np.array(union), already_log=True
        )
        rows = rows[rows["n_cells"] >= ms.MIN_CELLS_PER_DONOR_CT].copy()
        meta = pd.DataFrame({"donor_id": sample, "age": obs_age, "sex": obs_sex}).drop_duplicates("donor_id")
        meta = meta.set_index("donor_id")
        rows["donor_id"] = [donor_levels[i] for i in rows["donor_code"]]
        rows["cell_type"] = [ct_levels[i] for i in rows["cell_code"]]
        rows["organ"] = organ
        rows["cohort"] = f"AFCA_{organ}"
        rows["dataset"] = "Aging Fly Cell Atlas GSE218661"
        rows["age"] = rows["donor_id"].map(meta["age"]).astype(float)
        rows["age_unit"] = "days"
        rows["sex"] = rows["donor_id"].map(meta["sex"])
        rows["age_bin"] = rows["age"].map(lambda a: {30.0: "mature30", 50.0: "mature50", 70.0: "old70"}.get(a, "other"))
        rows["covariate"] = rows["sex"]
        info[organ] = {"n_pools": len(donor_levels), "n_genes_scored": n_scored}
        keep_cols = ["cohort", "dataset", "organ", "cell_type", "donor_id", "age", "age_unit", "age_bin", "sex", "covariate", "n_cells"]
        keep_cols += [c for c in rows.columns if c.startswith("score_") or c.startswith("n_genes_detected_")]
        all_rows.append(rows[keep_cols])
        print(f"[fly] {organ}: {len(donor_levels)} pools, {len(rows)} pool-cell-type rows", flush=True)
    frame = pd.concat(all_rows, ignore_index=True)
    info["minutes"] = round((time.time() - t0) / 60, 1)
    return finish_arm(frame, "fly", info)


ARMS = {
    "gao": run_gao,
    "yazar": run_yazar,
    "psychad": run_psychad,
    "hbcc": run_hbcc,
    "mssm": run_mssm,
    "tms": run_tms,
    "worm": run_worm,
    "fly": run_fly,
}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--arm", choices=list(ARMS) + ["all"], required=True)
    args = parser.parse_args()
    arms = list(ARMS) if args.arm == "all" else [args.arm]
    for arm in arms:
        print(f"=== mTOR arm {arm} started {utc_now()} ===", flush=True)
        ARMS[arm]()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
