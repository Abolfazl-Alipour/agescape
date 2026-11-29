#!/usr/bin/env python3
"""
Hyperfunction v2, Arm C test: other species (human Yazar, human GTEx, worm).

Compares the developmental signature (young vs mature) to the aging
signature (mature vs old) derived in
scripts/run_hyperfunction_v2_arm_c_yazar.py,
scripts/run_hyperfunction_v2_arm_c_gtex.py, and
scripts/run_hyperfunction_v2_arm_c_worm.py, per unit (cell type or
tissue) and pooled across units. Genes significant in both contrasts
are compared for direction within each unit.

Run one species at a time: --species yazar, gtex, or worm. Fly is not
tested: the AFCA data have no young age group, and using the original
Fly Cell Atlas age-5 cells as the young group would confound dataset
with age (see reports/followup-hyperfunction-v2-feasibility.csv).

Age groups, pre-specified in the feasibility probe:
- Yazar (human blood): young 20 to 39 years, mature 40 to 59 years,
  old 60 years and older; donors younger than 20 excluded.
- GTEx (human bulk): young 20 to 29, mature 40 to 49 plus 50 to 59,
  old 70 to 79; donors aged 30 to 39 and 60 to 69 excluded.
- Worm (Gao atlas): young day 1, mature day 6, old day 14; day 12
  excluded as intermediate.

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

Primary units are units eligible for both contrasts that also pass the
floor-10 rule in both contrasts (at least 3 donors or samples per age
group each contributing at least 10 cells). GTEx bulk has no cells, so
there the floor-10 rule has no analogue and every eligible tissue is
primary. Sensitivity-only units (eligible for both but failing
floor-10 in at least one contrast) are reported descriptively in the
per-unit table only and are excluded from every BH family and from the
pooled tests.

Multiple-testing families, stated before any result was computed, per
species (each species is its own family set; no BH is run across
species):
- Family A (derivation): per-unit DE, BH within each unit, FDR below
  0.05. Applied in the Arm C derivation scripts; reused here.
- Family B1 (overlap): per-unit hypergeometric overlap tests for
  primary units plus one pooled-union overlap test (dev pooled union
  vs aging pooled union). BH across the tests.
- Family B2 (direction): per-unit binomial direction tests for
  primary units with at least 1 shared gene, plus the 3 pooled
  direction tests (unique-gene mean-log2FC primary, unit-gene-pair,
  unique-gene majority vote). BH across these tests.
- Family C (mTOR and growth programs): for each of the 2 prespecified
  sets (KEGG mTOR signaling, GO cell growth GO:0016049, species
  appropriate: human hsa04150, worm cel04150): enrichment in the dev
  pooled signature, enrichment in the aging pooled signature,
  direction agreement among set genes in both pooled signatures.
  6 tests named; BH across the testable ones. A direction test with
  no shared set gene is untestable and excluded from the BH family.

The donor (human donor, worm sample) is the inferential unit, never
the cell.

Model used for this implementation and report: Muse Spark.
"""

import argparse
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
from scipy.stats import binom, hypergeom
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parent.parent
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from src.set_seeds import set_seeds

RESULTS = REPO / "results"
MODEL = "Muse Spark"
FDR_THRESHOLD = 0.05
FC_THRESHOLD = 0.25

SPECIES_CONFIG = {
    "yazar": {
        "label": "Yazar human blood",
        "unit_column": "cell_type",
        "unit_word": "cell_type",
        "per_unit_file": "per-unit",
        "gene_set_species": "human",
    },
    "gtex": {
        "label": "GTEx human bulk",
        "unit_column": "tissue",
        "unit_word": "tissue",
        "per_unit_file": "per-tissue",
        "gene_set_species": "human",
    },
    "worm": {
        "label": "Gao worm atlas",
        "unit_column": "tissue",
        "unit_word": "tissue",
        "per_unit_file": "per-tissue",
        "gene_set_species": "worm",
    },
}

WORM_MT_GENES = {
    "atp-6", "ctb-1", "ctc-1", "ctc-2", "ctc-3",
    "nduo-1", "nduo-2", "nduo-3", "nduo-4", "nduo-5", "nduo-6",
}

set_seeds(42)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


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


def load_clean(species, gene, biotype):
    """Clean-gene filter, same rule as the Arm C derivation for the species."""
    gene = str(gene)
    if not gene or gene.lower() == "nan":
        return False
    if str(biotype) != "protein_coding":
        return False
    if species in ("yazar", "gtex"):
        if gene.startswith(("RPL", "RPS", "MT-")):
            return False
    else:
        if (
            gene.startswith("MTCE.")
            or gene in WORM_MT_GENES
            or gene.startswith(("rpl-", "rps-"))
        ):
            return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--species", choices=sorted(SPECIES_CONFIG), required=True,
        help="Species and dataset to test: yazar, gtex, or worm.",
    )
    args = parser.parse_args()
    species = args.species
    config = SPECIES_CONFIG[species]
    unit_column = config["unit_column"]
    prefix = f"followup-hyperfunction-v2-arm-c-{species}"

    start_time = utc_now()
    start_clock = time.time()
    print(f"Hyperfunction v2 Arm C test ({species}) started {start_time}", flush=True)

    eligibility = pd.read_csv(RESULTS / f"{prefix}-eligibility.csv")
    if "floor10_both" in eligibility.columns:
        primary_mask = eligibility["eligible_both"] & eligibility["floor10_both"]
    else:
        primary_mask = eligibility["eligible_both"]
    primary_units = sorted(eligibility.loc[primary_mask, unit_column].astype(str))
    all_units = sorted(eligibility.loc[eligibility["eligible_both"], unit_column].astype(str))
    print(
        f"Units eligible for both contrasts: {len(all_units)}; "
        f"primary (floor-10 in both): {len(primary_units)}",
        flush=True,
    )
    if not primary_units:
        raise RuntimeError(f"No primary unit for {species}")

    def load_de_files(label):
        sig_prefix = "dev" if label == "dev" else "age"
        sig_column = f"P1_{sig_prefix}_significant_before_filters"
        by_unit = {}
        for path in sorted(RESULTS.glob(f"{prefix}-{label}-de_*.csv")):
            frame = pd.read_csv(path, index_col=0)
            if unit_column not in frame.columns:
                raise ValueError(f"Missing {unit_column} column in {path}")
            unit = str(frame[unit_column].iloc[0])
            if frame[unit_column].astype(str).nunique() != 1:
                raise ValueError(f"Multiple units in {path}")
            tested = set(frame.index[frame["pvalue"].notna()].astype(str))
            biotypes = {
                str(g): str(r["gene_biotype"])
                for g, r in frame.iterrows()
                if "gene_biotype" in frame.columns
            }
            sig = {
                str(g): float(r["log2FC"])
                for g, r in frame[frame[sig_column]].iterrows()
                if load_clean(species, g, biotypes.get(str(g), "unknown"))
            }
            clean_universe = {
                g for g in tested
                if load_clean(species, g, biotypes.get(g, "unknown"))
            }
            by_unit[unit] = {
                "sig": sig,
                "clean_universe": clean_universe,
                "n_tested": len(tested),
            }
        return by_unit

    dev_by_unit = load_de_files("dev")
    age_by_unit = load_de_files("age")
    missing = (set(all_units) - set(dev_by_unit)) | (
        set(all_units) - set(age_by_unit)
    )
    if missing:
        raise RuntimeError(f"Missing DE files for units: {sorted(missing)}")

    per_unit_rows = []
    shared_rows = []
    family_b1_rows = []
    family_b2_rows = []
    for unit in all_units:
        dev_sig = dev_by_unit[unit]["sig"]
        age_sig = age_by_unit[unit]["sig"]
        universe = dev_by_unit[unit]["clean_universe"] & age_by_unit[unit]["clean_universe"]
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
        is_primary = unit in primary_units
        per_unit_rows.append(
            {
                "unit": unit,
                "primary": is_primary,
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
                    "primary": is_primary,
                    "gene": gene,
                    "dev_log2FC": dev_sig[gene],
                    "age_log2FC": age_sig[gene],
                    "same_direction": bool(
                        np.sign(dev_sig[gene]) == np.sign(age_sig[gene])
                    ),
                }
            )
        if not is_primary:
            continue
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
        RESULTS / f"{prefix}-{config['per_unit_file']}.csv", index=False
    )
    shared_frame = pd.DataFrame(
        shared_rows,
        columns=[
            "unit", "primary", "gene", "dev_log2FC", "age_log2FC",
            "same_direction",
        ],
    )
    shared_frame.to_csv(RESULTS / f"{prefix}-shared-genes.csv", index=False)

    # Pooled signatures are the derivation outputs (union across primary
    # units, direction from mean log2FC). Reload them for the pooled tests.
    dev_pooled = pd.read_csv(RESULTS / f"{prefix}-dev-p1-genes.csv")
    age_pooled = pd.read_csv(RESULTS / f"{prefix}-age-p1-genes.csv")
    dev_genes = set(dev_pooled["gene_symbol"].astype(str))
    age_genes = set(age_pooled["gene_symbol"].astype(str))
    dev_dir = dict(zip(dev_pooled["gene_symbol"].astype(str), dev_pooled["direction"]))
    age_dir = dict(zip(age_pooled["gene_symbol"].astype(str), age_pooled["direction"]))
    dev_mean = dict(zip(dev_pooled["gene_symbol"].astype(str), dev_pooled["mean_log2FC"]))
    age_mean = dict(zip(age_pooled["gene_symbol"].astype(str), age_pooled["mean_log2FC"]))
    pooled_universe = set()
    for unit in primary_units:
        pooled_universe |= (
            dev_by_unit[unit]["clean_universe"] & age_by_unit[unit]["clean_universe"]
        )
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
            "test": "pooled-union overlap",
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

    primary_shared = shared_frame[shared_frame["primary"]] if len(shared_frame) else shared_frame
    pair_same = int(primary_shared["same_direction"].sum()) if len(primary_shared) else 0
    pair_total = len(primary_shared)
    pair_p = binom_two_sided(pair_same, pair_total, 0.5)
    unique_same = sum(
        1 for g in pooled_shared
        if np.sign(dev_mean[g]) == np.sign(age_mean[g])
    )
    unique_total = len(pooled_shared)
    unique_p = binom_two_sided(unique_same, unique_total, 0.5)
    vote_rows = []
    if len(primary_shared):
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
    vote_frame = pd.DataFrame(vote_rows, columns=["gene", "same_direction"])
    vote_same = int(vote_frame["same_direction"].sum()) if len(vote_frame) else 0
    vote_total = len(vote_frame)
    vote_p = binom_two_sided(vote_same, vote_total, 0.5)
    vote_frame.to_csv(RESULTS / f"{prefix}-unique-gene-votes.csv", index=False)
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
    family_b.to_csv(RESULTS / f"{prefix}-overlap-direction-tests.csv", index=False)
    print(family_b.to_string(index=False), flush=True)

    # Family C: prespecified mTOR and growth programs, pooled signatures.
    gene_sets = pd.read_csv(RESULTS / "followup-hyperfunction-v2-gene-sets.csv")
    gene_sets = gene_sets[
        gene_sets["species"] == config["gene_set_species"]
    ].copy()
    family_c_rows = []
    program_rows = []
    for set_name, group in gene_sets.groupby("set", sort=True):
        set_genes = set(group["gene_symbol"].astype(str))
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
    family_c.to_csv(RESULTS / f"{prefix}-program-tests.csv", index=False)
    pd.DataFrame(program_rows).to_csv(
        RESULTS / f"{prefix}-program-genes.csv", index=False
    )
    print(family_c.to_string(index=False), flush=True)

    min_same_for_sig = None
    for k in range(unique_total + 1):
        if binom_two_sided(k, unique_total, 0.5) < 0.05 and k > unique_total / 2:
            min_same_for_sig = k
            break
    end_time = utc_now()
    summary = {
        "model": MODEL,
        "species": species,
        "test_start_utc": start_time,
        "test_end_utc": end_time,
        "test_duration_s": time.time() - start_clock,
        "n_units_eligible_both": len(all_units),
        "n_units_primary": len(primary_units),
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
    pd.DataFrame([summary]).to_csv(RESULTS / f"{prefix}-summary.csv", index=False)
    print(f"Hyperfunction v2 Arm C test ({species}) finished {end_time}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
