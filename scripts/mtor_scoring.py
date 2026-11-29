#!/usr/bin/env python3
"""Shared scoring library for the mTOR trajectory test (Phase 2).

One scoring method is used by every arm, so all arms are computed
identically. The score for one donor (or one pool) in one cell type is
the mean, across the genes of a gene set, of the pseudobulk value of
each gene. The pseudobulk value of a gene is the mean across the cells
of that donor and cell type of the log1p normalized count of that gene.
For count matrices the per-cell value is log1p(CPM), counts per
million, exactly as in the transport test. For matrices that already
store log1p normalized values (AFCA), the stored values are used as
they are. For PsychAD the supplied assays hold pseudobulk counts, so
they are CPM normalized and log1p transformed the same way.

mTOR is a protein complex. Its activity is phosphorylation, which RNA
cannot see. This test reads mTORC1 activity through the transcriptional
targets of mTORC1, so every score here is an RNA proxy, not a direct
measure of mTOR activity.
"""

from __future__ import annotations

import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"
DATA_ROOT = Path("/home/reza/projects/agescape-revision-data")

MIN_CELLS_PER_DONOR_CT = 20
CHUNK = 5000


def _read_genes(path: Path) -> list[str]:
    frame = pd.read_csv(path, comment="#")
    return [str(g).strip() for g in frame.iloc[:, 0].tolist()]


def load_human_sets() -> dict[str, list[str]]:
    """Human gene sets. Returns name -> list of human gene symbols."""
    return {
        "mtorc1_full": _read_genes(RESULTS / "mtor-geneset-HALLMARK_MTORC1_SIGNALING.csv"),
        "mtorc1_noncc": _read_genes(RESULTS / "mtor-geneset-mtorc1-noncellcycle.csv"),
        "mtorc1_cc": _read_genes(RESULTS / "mtor-geneset-mtorc1-cellcycle.csv"),
        "pi3k_akt_mtor": _read_genes(RESULTS / "mtor-geneset-HALLMARK_PI3K_AKT_MTOR_SIGNALING.csv"),
        "glycolysis": _read_genes(RESULTS / "mtor-geneset-HALLMARK_GLYCOLYSIS.csv"),
        "oxphos": _read_genes(RESULTS / "mtor-geneset-HALLMARK_OXIDATIVE_PHOSPHORYLATION.csv"),
        "fatty_acid": _read_genes(RESULTS / "mtor-geneset-HALLMARK_FATTY_ACID_METABOLISM.csv"),
    }


def load_mouse_sets() -> dict[str, list[str]]:
    """Mouse gene sets. Returns name -> list of mouse gene symbols."""
    frame = pd.read_csv(RESULTS / "mtor-geneset-mtorc1-mouse.csv", comment="#")
    mapped = frame.loc[frame["mapped"] == True, "mouse_gene_symbol"].astype(str).tolist()
    supp = pd.read_csv(RESULTS / "mtor-geneset-mtorc1-mouse-supplement-compara106.csv", comment="#")
    supplement = supp["mouse_gene_symbol"].astype(str).tolist()
    cc = set(load_human_sets()["mtorc1_cc"])
    noncc = set(load_human_sets()["mtorc1_noncc"])
    human_of_mouse = dict(zip(frame["mouse_gene_symbol"].astype(str), frame["human_gene_symbol"].astype(str)))
    out = {
        "mtorc1_full": mapped,
        "mtorc1_noncc": [m for m in mapped if human_of_mouse.get(m) in noncc],
        "mtorc1_cc": [m for m in mapped if human_of_mouse.get(m) in cc],
        "mtorc1_full_200gene": mapped + supplement,
        "mtorc1_noncc_200gene": [m for m in mapped if human_of_mouse.get(m) in noncc]
        + [s for s, h in zip(supplement, supp["human_gene_symbol"].astype(str)) if h in noncc],
        "mtorc1_cc_200gene": [m for m in mapped if human_of_mouse.get(m) in cc]
        + [s for s, h in zip(supplement, supp["human_gene_symbol"].astype(str)) if h in cc],
    }
    other = pd.read_csv(RESULTS / "mtor-geneset-other-sets-mouse.csv", comment="#")
    rename = {
        "HALLMARK_PI3K_AKT_MTOR_SIGNALING": "pi3k_akt_mtor",
        "HALLMARK_GLYCOLYSIS": "glycolysis",
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION": "oxphos",
        "HALLMARK_FATTY_ACID_METABOLISM": "fatty_acid",
    }
    for raw_name, short in rename.items():
        sub = other[(other["gene_set"] == raw_name) & (other["mapped"] == True)]
        out[short] = sub["mouse_gene_symbol"].astype(str).tolist()
    return out


def _diopt_groups(path: Path, symbol_col: str, min_score: int) -> tuple[dict[str, list[list[str]]], dict[str, list[str]]]:
    """DIOPT best-match groups per human gene.

    Returns (groups, excluded) where groups maps a human gene to a list
    of tied best-match target symbols (one group per human gene; a
    group with more than one symbol is a tie and is averaged), and
    excluded maps a human gene to its low best score when the best
    score is below min_score.
    """
    frame = pd.read_csv(path, comment="#")
    frame = frame[frame["mapped"] == True].copy()
    frame["diopt_score"] = frame["diopt_score"].astype(float)
    groups: dict[str, list[list[str]]] = {}
    excluded: dict[str, list[str]] = {}
    cc = set(load_human_sets()["mtorc1_cc"])
    for human, sub in frame.groupby("human_gene_symbol"):
        best = float(sub["diopt_score"].max())
        tied = sorted({str(s) for s in sub.loc[sub["diopt_score"] == best, symbol_col].dropna().tolist()})
        if best < min_score:
            excluded[str(human)] = [f"best DIOPT score {best:g}"]
            continue
        groups[str(human)] = [tied]
    return groups, excluded


def load_fly_sets() -> dict[str, dict[str, list[list[str]]]]:
    """Fly gene sets as per-human-gene tie groups of fly symbols."""
    path = RESULTS / "mtor-geneset-mtorc1-fly.csv"
    cc = set(load_human_sets()["mtorc1_cc"])
    noncc = set(load_human_sets()["mtorc1_noncc"])
    out: dict[str, dict[str, list[list[str]]]] = {}
    for label, cutoff in (("primary", 3), ("sens_all", 0)):
        groups, _ = _diopt_groups(path, "fly_matrix_symbol", cutoff)
        out[f"mtorc1_full_{label}"] = groups
        out[f"mtorc1_noncc_{label}"] = {h: g for h, g in groups.items() if h in noncc}
        out[f"mtorc1_cc_{label}"] = {h: g for h, g in groups.items() if h in cc}
    return out


def load_worm_sets() -> dict[str, dict[str, list[list[str]]]]:
    """Worm gene sets as per-human-gene tie groups of worm symbols."""
    path = RESULTS / "mtor-geneset-mtorc1-worm.csv"
    cc = set(load_human_sets()["mtorc1_cc"])
    noncc = set(load_human_sets()["mtorc1_noncc"])
    out: dict[str, dict[str, list[list[str]]]] = {}
    for label, cutoff in (("primary", 3), ("sens_all", 0)):
        groups, _ = _diopt_groups(path, "worm_matrix_symbol", cutoff)
        out[f"mtorc1_full_{label}"] = groups
        out[f"mtorc1_noncc_{label}"] = {h: g for h, g in groups.items() if h in noncc}
        out[f"mtorc1_cc_{label}"] = {h: g for h, g in groups.items() if h in cc}
    return out


def diopt_excluded(path: Path, min_score: int = 3) -> dict[str, float]:
    """Human genes whose best DIOPT match scores below min_score."""
    frame = pd.read_csv(path, comment="#")
    frame = frame[frame["mapped"] == True].copy()
    best = frame.groupby("human_gene_symbol")["diopt_score"].max()
    return {str(h): float(s) for h, s in best[best < min_score].items()}


def build_set_indices(
    gene_symbols: list[str], sets: dict[str, list[str] | dict[str, list[list[str]]]]
) -> tuple[dict[str, list[list[int]]], dict[str, int], dict[str, int], list[int]]:
    """Turn gene sets into index groups over a matrix gene list.

    Returns (set_index_groups, n_human_genes, n_groups_scored,
    union_indices). A group is one human gene: a single matrix index,
    or several indices averaged for a DIOPT tie. Groups with no symbol
    present in the matrix are dropped and counted as missing.
    """
    lookup = {g: i for i, g in enumerate(gene_symbols)}
    set_groups: dict[str, list[list[int]]] = {}
    n_human: dict[str, int] = {}
    n_scored: dict[str, int] = {}
    union: set[int] = set()
    for name, spec in sets.items():
        groups: list[list[int]] = []
        if isinstance(spec, dict):
            n_human[name] = len(spec)
            for _human, tie_groups in spec.items():
                for symbols in tie_groups:
                    idx = [lookup[s] for s in symbols if s in lookup]
                    if idx:
                        groups.append(idx)
        else:
            n_human[name] = len(spec)
            for symbol in spec:
                if symbol in lookup:
                    groups.append([lookup[symbol]])
        set_groups[name] = groups
        n_scored[name] = len(groups)
        for group in groups:
            union.update(group)
    return set_groups, n_human, n_scored, sorted(union)


def score_from_pseudobulk(
    pseudobulk: np.ndarray, set_groups: dict[str, list[list[int]]], local_lookup: dict[int, int]
) -> dict[str, np.ndarray]:
    """Score per (donor, cell type) from a genes x pairs pseudobulk matrix.

    pseudobulk rows are matrix gene indices in the order of the union
    index list; local_lookup maps a matrix gene index to its row.
    Each set score is the mean across human genes of the per-gene
    pseudobulk value, with DIOPT ties averaged first.
    """
    out: dict[str, np.ndarray] = {}
    for name, groups in set_groups.items():
        if not groups:
            out[name] = np.full(pseudobulk.shape[1], np.nan)
            continue
        vals = np.empty((len(groups), pseudobulk.shape[1]))
        for i, group in enumerate(groups):
            rows = [local_lookup[g] for g in group]
            vals[i] = pseudobulk[rows, :].mean(axis=0)
        out[name] = vals.mean(axis=0)
    return out


def decode_str_array(arr: np.ndarray) -> np.ndarray:
    return np.array(
        [v.decode("utf-8", "replace") if isinstance(v, (bytes, np.bytes_)) else str(v) for v in np.asarray(arr).ravel()],
        dtype=object,
    )


def read_obs_column(group: h5py.Group, name: str) -> np.ndarray:
    """Read one anndata obs column, decoding categoricals and strings."""
    item = group[name]
    if isinstance(item, h5py.Group):
        if "values" in item and "mask" in item:
            # Pandas nullable boolean: values plus a missing mask.
            vals = np.asarray(item["values"][:])
            mask = np.asarray(item["mask"][:]).astype(bool)
            if vals.dtype == bool:
                return (vals & ~mask).astype(object)
            out = vals.astype(object)
            out[mask] = None
            return out
        if "categories" in item and "codes" in item:
            cats = decode_str_array(item["categories"][:])
            codes = np.asarray(item["codes"][:])
            vals = cats[np.maximum(codes, 0)].astype(object)
            vals[codes < 0] = "nan"
            return vals
        if "categories" in item:
            cats = decode_str_array(item["categories"][:])
            codes = np.asarray(item["codes"][:]) if "codes" in item else None
            if codes is not None:
                vals = cats[np.maximum(codes, 0)].astype(object)
                vals[codes < 0] = "nan"
                return vals
        raise ValueError(f"obs column {name} is a group without categories/codes")
    values = item[:]
    if values.dtype.kind in "SUO":
        return decode_str_array(values)
    if values.dtype == bool:
        return values.astype(object)
    return values


def read_obs_categories(group: h5py.Group, name: str) -> np.ndarray:
    """Read one anndata obs column stored under obs/__categories."""
    if "__categories" in group and name in group["__categories"]:
        cats = decode_str_array(group["__categories"][name][:])
        codes = np.asarray(group[name][:])
        vals = cats[np.maximum(codes, 0)].astype(object)
        vals[codes < 0] = "nan"
        return vals
    return read_obs_column(group, name)


def read_var_symbols(handle: h5py.File, var_group: str = "var", symbol_col: str | None = None) -> np.ndarray:
    """Gene symbols for a matrix: feature_name if present, else the index."""
    vgrp = handle[var_group]
    if symbol_col is not None and symbol_col in vgrp:
        return read_obs_column(vgrp, symbol_col)
    if "feature_name" in vgrp:
        return read_obs_column(vgrp, "feature_name")
    idx_key = vgrp.attrs.get("_index", "_index")
    if isinstance(idx_key, bytes):
        idx_key = idx_key.decode("utf-8")
    return decode_str_array(vgrp[str(idx_key)][:]).astype(str)


def read_csr_block(group: h5py.Group, start: int, stop: int, n_vars: int, indptr: np.ndarray) -> sp.csr_matrix:
    p0, p1 = int(indptr[start]), int(indptr[stop])
    return sp.csr_matrix(
        (group["data"][p0:p1], group["indices"][p0:p1], indptr[start : stop + 1] - p0),
        shape=(stop - start, n_vars),
    )


def score_counts_h5ad(
    path: Path,
    matrix_slot: str,
    gene_symbols: np.ndarray,
    donor_codes: np.ndarray,
    cell_codes: np.ndarray,
    keep_mask: np.ndarray,
    set_groups: dict[str, list[list[int]]],
    union_indices: np.ndarray,
    already_log: bool = False,
    chunk: int = CHUNK,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Score one count matrix in chunks.

    donor_codes and cell_codes are integer codes per cell (length
    n_obs); keep_mask selects the cells to use. Returns a DataFrame
    with one row per (donor, cell type) pair and one score column per
    set, plus n_cells and n_genes_detected per set. Gene detection for
    a pair counts cells in the pair with a nonzero value for that gene.
    """
    n_donors = int(donor_codes.max()) + 1 if len(donor_codes) else 0
    n_cells_types = int(cell_codes.max()) + 1 if len(cell_codes) else 0
    n_pairs = n_donors * n_cells_types
    pair_code_all = donor_codes * n_cells_types + cell_codes
    n_union = len(union_indices)
    sums = np.zeros((n_union, n_pairs), dtype=np.float64)
    detected = np.zeros((n_union, n_pairs), dtype=np.float64)
    counts = np.zeros(n_pairs, dtype=np.int64)
    local_lookup = {int(g): i for i, g in enumerate(union_indices)}
    with h5py.File(path, "r") as handle:
        group = handle[matrix_slot]
        n_obs = int(group.attrs["shape"][0])
        n_vars = int(group.attrs["shape"][1])
        indptr = group["indptr"][:].astype(np.int64)
        for start in range(0, n_obs, chunk):
            stop = min(start + chunk, n_obs)
            keep = keep_mask[start:stop]
            if not keep.any():
                continue
            block = read_csr_block(group, start, stop, n_vars, indptr)
            if already_log:
                dense = block[:, union_indices].toarray().astype(np.float64)
            else:
                library = np.asarray(block.sum(axis=1)).ravel()
                matrix = block[:, union_indices].astype(np.float64)
                scale = 1e6 / np.where(library > 0, library, 1.0)
                matrix.data *= np.repeat(scale, np.diff(matrix.indptr))
                matrix.data = np.log1p(matrix.data)
                dense = matrix.toarray()
                del matrix
            del block
            pair_chunk = pair_code_all[start:stop][keep]
            dense_keep = dense[keep]
            unique_pairs, inverse = np.unique(pair_chunk, return_inverse=True)
            n_up = len(unique_pairs)
            onehot = sp.csr_matrix(
                (np.ones(len(pair_chunk)), (np.arange(len(pair_chunk)), inverse)),
                shape=(len(pair_chunk), n_up),
            )
            sums[:, unique_pairs] += dense_keep.T @ onehot
            detected[:, unique_pairs] += (dense_keep > 0).T @ onehot
            counts[unique_pairs] += np.bincount(inverse, minlength=n_up)
            del dense, dense_keep, onehot
    present = np.flatnonzero(counts)
    pseudobulk = sums[:, present] / counts[present]
    det_frac = detected[:, present] / counts[present]
    scores = score_from_pseudobulk(pseudobulk, set_groups, local_lookup)
    rows = pd.DataFrame(
        {
            "donor_code": present // n_cells_types,
            "cell_code": present % n_cells_types,
            "n_cells": counts[present],
        }
    )
    for name, values in scores.items():
        rows[f"score_{name}"] = values
        groups = set_groups[name]
        if groups:
            det = np.zeros(len(present))
            for group in groups:
                r = [local_lookup[g] for g in group]
                det += (det_frac[r, :].mean(axis=0) > 0).astype(float)
            rows[f"n_genes_detected_{name}"] = det.astype(int)
        else:
            rows[f"n_genes_detected_{name}"] = 0
    info = {"n_pairs": int(len(present)), "n_cells_kept": int(keep_mask.sum())}
    return rows, info


def age_bin_human(age_years: float) -> str:
    if age_years < 20:
        return "under20"
    if age_years < 40:
        return "young"
    if age_years < 60:
        return "mature"
    return "old"


def ols_all(y: np.ndarray, X: np.ndarray) -> dict[str, np.ndarray]:
    """Ordinary least squares returning all coefficients with SEs and p values."""
    from scipy import stats as _stats

    y = np.asarray(y, float).ravel()
    X = np.asarray(X, float)
    n, k = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = n - k
    s2 = float(resid @ resid) / max(dof, 1)
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-300))
    tstat = beta / se
    p = 2 * _stats.t.sf(np.abs(tstat), max(dof, 1))
    return {"beta": beta, "se": se, "p": p, "cov": cov, "dof": dof, "n": n}
