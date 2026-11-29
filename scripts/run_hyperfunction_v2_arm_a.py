#!/usr/bin/env python3
"""
Hyperfunction v2, Arm A: same cell type tracked across ages (mouse).

For each cell type (unit) eligible for BOTH the developmental contrast
(3m vs 18m) and the aging contrast (18m vs 30m), both signatures are
derived in that SAME unit with the same method, and genes significant
in both contrasts are compared for direction within the unit.

Inputs are the per-unit DE files produced by the v1 developmental
derivation (scripts/run_hyperfunction_dev_derivation.py, branch
hyperfunction-test, head ac53bac) and the mature P1m derivation
(scripts/run_mature_p1m_derivation.py, master). Both used PyDESeq2,
design sex plus age group, eligibility at least 3 mice and at least
50 cells on both sides per unit, the floor-10 rule, uniform BH
(independent_filter=False) with an independent BH recomputation,
FDR below 0.05, absolute log2FC at least 0.25, and the same clean-gene
filters. No DE is refit here; this script only re-reads those DE files
and applies the same significance and clean-gene rules per unit.

Primary unit set: the 11 units eligible for both contrasts AND passing
the floor-10 rule in both contrasts. The 4 further units eligible for
both contrasts but failing floor-10 in at least one contrast are
reported as descriptive sensitivity rows only and are excluded from
every BH family.

Pooled direction tests (pre-specified before any result was computed):
- PRIMARY: unique-gene pooled count. Each gene significant in both
  contrasts in at least one primary unit gets one vote. Its
  developmental direction is the sign of its mean dev log2FC across
  primary units where it is significant in the dev contrast; its aging
  direction is the sign of its mean aging log2FC across primary units
  where it is significant in the aging contrast. Same when the signs
  agree. Binomial two-sided test against 50 percent.
- SECONDARY: unit-gene-pair pooled count. Every unit-gene pair
  significant in both contrasts in that unit gets one vote.
- SECONDARY: unique-gene majority vote. Each gene gets one vote from
  the majority of its unit-gene pairs; ties are broken by the
  mean-log2FC rule above.

Multiple-testing families, stated before any result was computed:
- Family A (derivation): per-unit DE, BH within each unit, FDR below
  0.05. Applied in the v1 and P1m derivation scripts; reused here.
- Family B1 (Arm A overlap): per-unit hypergeometric overlap tests
  (11 primary units) plus one pooled-union overlap test (dev pooled
  union vs aging pooled union across the 11 primary units). BH across
  the 12 tests.
- Family B2 (Arm A direction): per-unit binomial direction tests for
  primary units with at least 1 shared gene, plus the 3 pooled
  direction tests (unique-gene mean-log2FC primary, unit-gene-pair,
  unique-gene majority vote). BH across these tests.
- Family C (Arm A mTOR and growth programs): for each of the 2
  prespecified sets (KEGG mTOR signaling mmu04150, GO cell growth
  GO:0016049): enrichment in the dev pooled signature, enrichment in
  the aging pooled signature, direction agreement among set genes in
  both pooled signatures. 6 tests named; BH across the testable ones.
  A direction test with no shared set gene is untestable and excluded
  from the BH family.

The mouse (donor) is the inferential unit, never the cell. All counts
here are gene counts or donor counts, not cell counts.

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
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, hypergeom
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

RESULTS = REPO / "results"
REF_DIR = REPO / "data" / "reference"
MODEL = "Muse Spark"
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25

set_seeds(42)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def safe_unit_name(unit):
    return unit.replace("::", "__").replace(" ", "_").replace(",", "").replace("-", "_")


def binom_two_sided(k, n, p=0.5):
    """Exact two-sided binomial p-value, the definition scipy binomtest uses."""
    if n == 0:
        return float("nan")
    probs = binom.pmf(np.arange(n + 1), n, p)
    p_obs = binom.pmf(k, n, p)
    return float(probs[probs <= p_obs + 1e-15].sum())


def hypergeom_enrichment_p(k, M, K, n):
    """One-sided hypergeometric p-value for at least k successes."""
    if n == 0 or K == 0 or M == 0:
        return float("nan")
    return float(hypergeom.sf(k - 1, M, K, n))


def load_bh_adjust(pvalues):
    """Benjamini-Hochberg across a list of p-values; NaN stays NaN."""
    values = np.array(pvalues, dtype=float)
    adjusted = np.full(len(values), np.nan)
    valid = ~np.isnan(values)
    if valid.any():
        adjusted[valid] = multipletests(values[valid], method="fdr_bh")[1]
    return adjusted


def load_clean_gene(gene, unit, biotypes):
    """Same clean-gene filter as the P1m and P1d derivations."""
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
    if (
        "Lung" in unit
        and any(
            immune in unit
            for immune in ["B cell", "CD4", "NK", "monocyte", "macrophage"]
        )
        and gene in ["Mgp", "Col3a1"]
    ):
        return False
    if "Kidney" in unit and gene in ["Ins1", "Ins2"]:
        return False
    return True


def load_unit_significant(de_path, sig_column):
    """Clean significant genes for one unit and one contrast.

    Returns (significant dict gene -> log2FC, tested set of genes with a
    non-missing raw p-value). The clean filter is applied per unit.
    """
    frame = pd.read_csv(de_path, index_col=0)
    unit = str(frame["unit"].iloc[0])
    tested = set(frame.index[frame["pvalue"].notna()].astype(str))
    sig = frame[frame[sig_column]]
    return unit, {
        str(g): float(r["log2FC"])
        for g, r in sig.iterrows()
        if load_clean_gene(g, unit, BIOTYPES)
    }, tested


def load_pooled_signature(entries):
    """Union signature across units; direction from mean log2FC.

    entries is a list of (unit, gene, log2FC). Returns a frame with one
    row per gene: direction, mean log2FC, units.
    """
    if not entries:
        return pd.DataFrame(
            columns=["gene", "direction", "mean_log2FC", "n_units", "units_list"]
        )
    frame = pd.DataFrame(entries, columns=["unit", "gene", "log2FC"])
    rows = []
    for gene, group in frame.groupby("gene", sort=True):
        mean_lfc = float(group["log2FC"].mean())
        rows.append(
            {
                "gene": gene,
                "direction": "UP" if mean_lfc > 0 else "DOWN",
                "mean_log2FC": mean_lfc,
                "n_units": int(group["unit"].nunique()),
                "units_list": ";".join(sorted(group["unit"].unique())),
            }
        )
    return pd.DataFrame(rows)


BIOTYPES = {}


def main():
    global BIOTYPES
    start_time = utc_now()
    start_clock = time.time()
    print(f"Hyperfunction v2 Arm A started {start_time}", flush=True)

    chrom_df = pd.read_csv(REF_DIR / "mouse-gene-chromosomes.csv").set_index(
        "mouse_gene_symbol"
    )
    BIOTYPES = chrom_df["gene_biotype"].to_dict()

    dev_elig = pd.read_csv(RESULTS / "followup-hyperfunction-dev-eligibility.csv")
    p1m_elig = pd.read_csv(RESULTS / "followup-mature-p1m-eligibility.csv")
    merged = dev_elig.merge(
        p1m_elig[["unit", "eligible", "p1m_floor10_eligible"]],
        on="unit", suffixes=("_dev", "_p1m"),
    )
    both = merged[
        (merged["eligible_dev"] == "yes") & (merged["eligible_p1m"] == "yes")
    ].copy()
    both["floor10_both"] = (
        (both["dev_floor10_eligible"] == True)  # noqa: E712
        & (both["p1m_floor10_eligible"] == True)  # noqa: E712
    )
    primary_units = sorted(both.loc[both["floor10_both"], "unit"])
    sensitivity_units = sorted(both.loc[~both["floor10_both"], "unit"])
    print(
        f"Units eligible for both contrasts: {len(both)}; primary "
        f"(floor-10 in both): {len(primary_units)}; sensitivity only: "
        f"{len(sensitivity_units)}",
        flush=True,
    )
    for unit in primary_units:
        print(f"  primary: {unit}", flush=True)
    for unit in sensitivity_units:
        print(f"  sensitivity only: {unit}", flush=True)

    # --- Per-unit significant sets, both contrasts ---
    per_unit = {}
    for unit in sorted(both["unit"]):
        dev_path = RESULTS / f"followup-hyperfunction-dev-de_{safe_unit_name(unit)}.csv"
        p1m_path = RESULTS / f"followup-mature-p1m-de_{safe_unit_name(unit)}.csv"
        if not dev_path.exists():
            raise FileNotFoundError(f"Missing dev DE file for {unit}: {dev_path}")
        if not p1m_path.exists():
            raise FileNotFoundError(f"Missing P1m DE file for {unit}: {p1m_path}")
        _, dev_sig, dev_tested = load_unit_significant(
            dev_path, "P1d_significant_before_filters"
        )
        _, age_sig, age_tested = load_unit_significant(
            p1m_path, "P1m_significant_before_filters"
        )
        clean_universe = {
            g for g in (dev_tested & age_tested)
            if load_clean_gene(g, unit, BIOTYPES)
        }
        per_unit[unit] = {
            "dev_sig": dev_sig,
            "age_sig": age_sig,
            "clean_universe": clean_universe,
            "dev_tested": dev_tested,
            "age_tested": age_tested,
            "primary": unit in primary_units,
        }

    # --- Per-unit overlap and direction ---
    per_unit_rows = []
    shared_rows = []
    family_b1_rows = []
    family_b2_rows = []
    for unit in sorted(per_unit):
        info = per_unit[unit]
        dev_sig = info["dev_sig"]
        age_sig = info["age_sig"]
        universe = info["clean_universe"]
        shared = sorted(set(dev_sig) & set(age_sig))
        same = sum(1 for g in shared if np.sign(dev_sig[g]) == np.sign(age_sig[g]))
        reverse = len(shared) - same
        expected = (
            len(dev_sig) * len(age_sig) / len(universe) if universe else float("nan")
        )
        overlap_p = hypergeom_enrichment_p(
            len(shared), len(universe), len(age_sig), len(dev_sig)
        )
        direction_p = binom_two_sided(same, len(shared), 0.5)
        per_unit_rows.append(
            {
                "unit": unit,
                "primary_floor10_both": bool(info["primary"]),
                "n_dev_significant_clean": len(dev_sig),
                "n_age_significant_clean": len(age_sig),
                "n_clean_universe": len(universe),
                "n_shared": len(shared),
                "expected_shared": expected,
                "fold_enrichment": len(shared) / expected if expected else float("nan"),
                "overlap_p_value": overlap_p,
                "n_same_direction": same,
                "n_reverse_direction": reverse,
                "direction_p_value": direction_p,
            }
        )
        for gene in shared:
            shared_rows.append(
                {
                    "unit": unit,
                    "primary_floor10_both": bool(info["primary"]),
                    "gene": gene,
                    "dev_log2FC": dev_sig[gene],
                    "age_log2FC": age_sig[gene],
                    "same_direction": bool(np.sign(dev_sig[gene]) == np.sign(age_sig[gene])),
                }
            )
        if info["primary"]:
            family_b1_rows.append(
                {
                    "family": "B1",
                    "test": f"{unit} overlap",
                    "universe_n": len(universe),
                    "n_signature_a": len(dev_sig),
                    "n_signature_b": len(age_sig),
                    "observed_overlap": len(shared),
                    "expected_overlap": expected,
                    "fold_enrichment": len(shared) / expected if expected else float("nan"),
                    "p_value": overlap_p,
                    "q_value_bh": np.nan,
                }
            )
            if shared:
                family_b2_rows.append(
                    {
                        "family": "B2",
                        "test": f"{unit} direction agreement",
                        "universe_n": len(shared),
                        "n_same_direction": same,
                        "n_reverse_direction": reverse,
                        "observed_overlap": same,
                        "expected_overlap": len(shared) / 2,
                        "fold_enrichment": np.nan,
                        "p_value": direction_p,
                        "q_value_bh": np.nan,
                    }
                )
    per_unit_frame = pd.DataFrame(per_unit_rows)
    per_unit_frame.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-per-unit.csv", index=False
    )
    shared_frame = pd.DataFrame(shared_rows)
    shared_frame.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-shared-genes.csv", index=False
    )

    # --- Pooled signatures across primary units ---
    dev_entries = []
    age_entries = []
    for unit in primary_units:
        for gene, lfc in per_unit[unit]["dev_sig"].items():
            dev_entries.append((unit, gene, lfc))
        for gene, lfc in per_unit[unit]["age_sig"].items():
            age_entries.append((unit, gene, lfc))
    dev_pooled = load_pooled_signature(dev_entries)
    age_pooled = load_pooled_signature(age_entries)
    dev_pooled.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-dev-pooled-genes.csv", index=False
    )
    age_pooled.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-age-pooled-genes.csv", index=False
    )
    pooled_universe = set()
    for unit in primary_units:
        pooled_universe |= per_unit[unit]["clean_universe"]
    dev_genes = set(dev_pooled["gene"])
    age_genes = set(age_pooled["gene"])
    pooled_shared = dev_genes & age_genes
    pooled_expected = (
        len(dev_genes & pooled_universe) * len(age_genes & pooled_universe)
        / len(pooled_universe)
        if pooled_universe else float("nan")
    )
    pooled_overlap_p = hypergeom_enrichment_p(
        len(pooled_shared), len(pooled_universe),
        len(age_genes & pooled_universe), len(dev_genes & pooled_universe),
    )
    family_b1_rows.append(
        {
            "family": "B1",
            "test": "pooled-union overlap (11 primary units)",
            "universe_n": len(pooled_universe),
            "n_signature_a": len(dev_genes & pooled_universe),
            "n_signature_b": len(age_genes & pooled_universe),
            "observed_overlap": len(pooled_shared),
            "expected_overlap": pooled_expected,
            "fold_enrichment": len(pooled_shared) / pooled_expected if pooled_expected else float("nan"),
            "p_value": pooled_overlap_p,
            "q_value_bh": np.nan,
        }
    )

    # --- Pooled direction: primary unique-gene mean-log2FC rule ---
    primary_shared = shared_frame[shared_frame["primary_floor10_both"]].copy()
    pair_same = int(primary_shared["same_direction"].sum())
    pair_total = len(primary_shared)
    pair_p = binom_two_sided(pair_same, pair_total, 0.5)

    dev_mean = dict(zip(dev_pooled["gene"], dev_pooled["mean_log2FC"]))
    age_mean = dict(zip(age_pooled["gene"], age_pooled["mean_log2FC"]))
    unique_same = sum(
        1 for g in pooled_shared
        if np.sign(dev_mean[g]) == np.sign(age_mean[g])
    )
    unique_total = len(pooled_shared)
    unique_p = binom_two_sided(unique_same, unique_total, 0.5)

    vote_rows = []
    for gene, group in primary_shared.groupby("gene", sort=True):
        n_same = int(group["same_direction"].sum())
        n_rev = int((~group["same_direction"]).sum())
        if n_same > n_rev:
            vote_same = True
        elif n_rev > n_same:
            vote_same = False
        else:
            vote_same = bool(np.sign(dev_mean[gene]) == np.sign(age_mean[gene]))
        vote_rows.append({"gene": gene, "same_direction": vote_same})
    vote_frame = pd.DataFrame(vote_rows)
    vote_same = int(vote_frame["same_direction"].sum()) if len(vote_frame) else 0
    vote_total = len(vote_frame)
    vote_p = binom_two_sided(vote_same, vote_total, 0.5)
    vote_frame.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-unique-gene-votes.csv", index=False
    )
    for label, same, total, p in [
        ("pooled unique-gene mean-log2FC direction (PRIMARY)", unique_same, unique_total, unique_p),
        ("pooled unit-gene-pair direction", pair_same, pair_total, pair_p),
        ("pooled unique-gene majority-vote direction", vote_same, vote_total, vote_p),
    ]:
        family_b2_rows.append(
            {
                "family": "B2",
                "test": label,
                "universe_n": total,
                "n_same_direction": same,
                "n_reverse_direction": total - same,
                "observed_overlap": same,
                "expected_overlap": total / 2 if total else float("nan"),
                "fold_enrichment": np.nan,
                "p_value": p,
                "q_value_bh": np.nan,
            }
        )

    family_b1 = pd.DataFrame(family_b1_rows)
    family_b1["q_value_bh"] = load_bh_adjust(family_b1["p_value"].tolist())
    family_b2 = pd.DataFrame(family_b2_rows)
    family_b2["q_value_bh"] = load_bh_adjust(family_b2["p_value"].tolist())
    family_b = pd.concat([family_b1, family_b2], ignore_index=True)
    family_b.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-overlap-direction-tests.csv",
        index=False,
    )
    print(family_b.to_string(index=False), flush=True)

    # --- Family C: prespecified mTOR and growth programs, pooled signatures ---
    gene_sets = pd.read_csv(RESULTS / "followup-hyperfunction-gene-sets.csv")
    family_c_rows = []
    program_rows = []
    dev_dir = dict(zip(dev_pooled["gene"], dev_pooled["direction"]))
    age_dir = dict(zip(age_pooled["gene"], age_pooled["direction"]))
    for set_name, group in gene_sets.groupby("set", sort=True):
        set_genes = set(group["mouse_gene_symbol"].astype(str))
        source = group["source"].iloc[0]
        accession = group["source_accession"].iloc[0]
        for sig_genes, sig_dir, label in [
            (dev_genes, dev_dir, "dev_pooled"),
            (age_genes, age_dir, "age_pooled"),
        ]:
            set_in_universe = set_genes & pooled_universe
            sig_in_universe = sig_genes & pooled_universe
            observed = len(set_in_universe & sig_in_universe)
            expected = (
                len(set_in_universe) * len(sig_in_universe) / len(pooled_universe)
                if pooled_universe else float("nan")
            )
            fold = observed / expected if expected else float("nan")
            p = hypergeom_enrichment_p(
                observed, len(pooled_universe), len(set_in_universe),
                len(sig_in_universe),
            )
            n_up = sum(
                1 for g in (set_in_universe & sig_in_universe) if sig_dir[g] == "UP"
            )
            family_c_rows.append(
                {
                    "family": "C",
                    "test": f"{set_name} enrichment in {label}",
                    "gene_set": set_name,
                    "source": source,
                    "source_accession": accession,
                    "universe_n": len(pooled_universe),
                    "n_set_in_universe": len(set_in_universe),
                    "n_signature_in_universe": len(sig_in_universe),
                    "observed_overlap": observed,
                    "expected_overlap": expected,
                    "fold_enrichment": fold,
                    "p_value": p,
                    "q_value_bh": np.nan,
                }
            )
            program_rows.append(
                {
                    "gene_set": set_name,
                    "source": source,
                    "source_accession": accession,
                    "signature": label,
                    "n_set_genes_total": len(set_genes),
                    "n_set_genes_in_clean_universe": len(set_in_universe),
                    "n_set_genes_in_signature": observed,
                    "n_set_genes_up_in_signature": n_up,
                    "n_set_genes_down_in_signature": observed - n_up,
                    "genes_in_signature": ";".join(
                        sorted(set_in_universe & sig_in_universe)
                    ),
                }
            )
        set_in_both = sorted((set_genes & pooled_universe) & pooled_shared)
        same = sum(1 for g in set_in_both if dev_dir[g] == age_dir[g])
        reverse = len(set_in_both) - same
        p_dir = binom_two_sided(same, len(set_in_both), 0.5) if set_in_both else float("nan")
        family_c_rows.append(
            {
                "family": "C",
                "test": f"{set_name} direction agreement dev vs age pooled",
                "gene_set": set_name,
                "source": source,
                "source_accession": accession,
                "universe_n": len(set_in_both),
                "n_set_in_universe": same,
                "n_signature_in_universe": reverse,
                "observed_overlap": same,
                "expected_overlap": len(set_in_both) / 2 if set_in_both else float("nan"),
                "fold_enrichment": np.nan,
                "p_value": p_dir,
                "q_value_bh": np.nan,
            }
        )
        program_rows.append(
            {
                "gene_set": set_name,
                "source": source,
                "source_accession": accession,
                "signature": "dev_vs_age_pooled_shared",
                "n_set_genes_total": len(set_genes),
                "n_set_genes_in_clean_universe": len(set_genes & pooled_universe),
                "n_set_genes_in_signature": len(set_in_both),
                "n_set_genes_up_in_signature": same,
                "n_set_genes_down_in_signature": reverse,
                "genes_in_signature": ";".join(set_in_both),
            }
        )
    family_c = pd.DataFrame(family_c_rows)
    family_c["q_value_bh"] = load_bh_adjust(family_c["p_value"].tolist())
    family_c.to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-program-tests.csv", index=False
    )
    pd.DataFrame(program_rows).to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-program-genes.csv", index=False
    )
    print(family_c.to_string(index=False), flush=True)

    # --- Power note for the primary pooled direction test ---
    min_same_for_sig = None
    for k in range(unique_total + 1):
        if binom_two_sided(k, unique_total, 0.5) < 0.05 and k > unique_total / 2:
            min_same_for_sig = k
            break
    end_time = utc_now()
    summary = {
        "model": MODEL,
        "test_start_utc": start_time,
        "test_end_utc": end_time,
        "test_duration_s": time.time() - start_clock,
        "n_units_eligible_both": len(both),
        "n_primary_units_floor10_both": len(primary_units),
        "n_sensitivity_units": len(sensitivity_units),
        "dev_pooled_total": len(dev_genes),
        "dev_pooled_up": int(sum(1 for g in dev_genes if dev_dir[g] == "UP")),
        "dev_pooled_down": int(sum(1 for g in dev_genes if dev_dir[g] == "DOWN")),
        "age_pooled_total": len(age_genes),
        "age_pooled_up": int(sum(1 for g in age_genes if age_dir[g] == "UP")),
        "age_pooled_down": int(sum(1 for g in age_genes if age_dir[g] == "DOWN")),
        "pooled_universe_n": len(pooled_universe),
        "pooled_union_overlap": len(pooled_shared),
        "pooled_union_expected": pooled_expected,
        "pooled_union_overlap_p": pooled_overlap_p,
        "primary_unique_gene_same": unique_same,
        "primary_unique_gene_reverse": unique_total - unique_same,
        "primary_unique_gene_total": unique_total,
        "primary_unique_gene_p": unique_p,
        "pair_same": pair_same,
        "pair_reverse": pair_total - pair_same,
        "pair_total": pair_total,
        "pair_p": pair_p,
        "majority_vote_same": vote_same,
        "majority_vote_reverse": vote_total - vote_same,
        "majority_vote_total": vote_total,
        "majority_vote_p": vote_p,
        "min_same_direction_for_p_lt_0.05": (
            min_same_for_sig if min_same_for_sig is not None else ""
        ),
        "family_b1_n_tests": len(family_b1),
        "family_b2_n_tests": len(family_b2),
        "family_c_n_tests": len(family_c),
        "family_c_n_testable": int(family_c["p_value"].notna().sum()),
    }
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-v2-arm-a-summary.csv", index=False
    )
    print(f"Hyperfunction v2 Arm A finished {end_time}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
