#!/usr/bin/env python3
"""
Hyperfunction test: compare the developmental signature (P1d, 3m vs 18m)
to the mature-to-old signature (P1m, 18m vs 30m) and to the original
young-to-old signature (P1), and test prespecified mTOR and growth programs.

Multiple-testing families, stated before any result was computed:
- Family A (derivation): per-unit differential expression, Benjamini-Hochberg
  within each unit, FDR below 0.05. Applied in the derivation script.
- Family B (signature overlap and direction): 6 tests. P1d vs P1m overlap
  (hypergeometric, one-sided enrichment); P1d vs P1m direction agreement
  (binomial, two-sided against 50 percent); P1d vs P1 overlap
  (hypergeometric); P1d vs P1 direction agreement (binomial); plus the two
  secondary raw-tier tests, P0d vs P0m overlap and direction agreement.
  BH across the 6.
- Family C (mTOR and growth programs): 6 tests. For each of the 2
  prespecified sets (KEGG mTOR signaling, GO cell growth): enrichment in P1d
  (hypergeometric), enrichment in P1m (hypergeometric), direction agreement
  among set genes present in both P1d and P1m (binomial). BH across the
  testable tests in this family. A test with no shared set genes is
  untestable and is excluded from the BH family; the family size is reported.

The gene sets were fixed before any enrichment result was computed, from
standard sources: KEGG mTOR signaling pathway (mmu04150) and Gene Ontology
cell growth (GO:0016049, descendants included), both retrieved 2026-11-29
and recorded in results/followup-hyperfunction-gene-sets.csv.

The mouse (donor) is the inferential unit, never the cell. All counts here
are gene counts or donor counts, not cell counts.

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

set_seeds(42)


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def binom_two_sided(k, n, p=0.5):
    """Exact two-sided binomial p-value: sum of P(X=x) for x with
    P(X=x) <= P(X=k). This is the definition scipy.stats.binomtest uses."""
    if n == 0:
        return float("nan")
    probs = binom.pmf(np.arange(n + 1), n, p)
    p_obs = binom.pmf(k, n, p)
    return float(probs[probs <= p_obs + 1e-15].sum())


def hypergeom_enrichment_p(k, M, K, n):
    """One-sided hypergeometric p-value for observing at least k successes
    when drawing n genes from a population of M containing K successes."""
    if n == 0 or K == 0 or M == 0:
        return float("nan")
    return float(hypergeom.sf(k - 1, M, K, n))


def is_clean_gene(gene, biotypes):
    """Unit-independent part of the clean-gene filter used in the P1m and
    P1d derivations. Returns True when the gene can appear in a cleaned
    signature. The four unit-specific exclusions (lung immune Mgp and
    Col3a1, kidney Ins1 and Ins2) are not applied here: those genes pass
    the filter in other units, so they are clean-eligible."""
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
    return True


def load_tested_genes(pattern):
    """Union of genes with a non-missing raw p-value across DE files
    matching the glob pattern. Returns a set of mouse gene symbols."""
    tested = set()
    files = sorted(RESULTS.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No DE files match {pattern}")
    for path in files:
        frame = pd.read_csv(path, index_col=0)
        if "pvalue" not in frame.columns:
            raise KeyError(f"{path.name} lacks a pvalue column")
        tested.update(frame.index[frame["pvalue"].notna()].astype(str))
    return tested


def bh_adjust(pvalues):
    """Benjamini-Hochberg across a list of p-values. NaN entries stay NaN
    and are excluded from the correction. Returns a list of adjusted values."""
    values = np.array(pvalues, dtype=float)
    adjusted = np.full(len(values), np.nan)
    valid = ~np.isnan(values)
    if valid.any():
        adjusted[valid] = multipletests(values[valid], method="fdr_bh")[1]
    return adjusted


def main():
    start_time = utc_now()
    start_clock = time.time()
    print(f"Hyperfunction test started {start_time}", flush=True)

    # --- Load signatures ---
    p1d = pd.read_csv(RESULTS / "followup-hyperfunction-dev-p1d-genes.csv")
    p0d = pd.read_csv(RESULTS / "followup-hyperfunction-dev-p0d-genes.csv")
    p1m = pd.read_csv(RESULTS / "followup-mature-p1m-genes.csv")
    p0m = pd.read_csv(RESULTS / "followup-mature-p1m-p0m-genes.csv")
    m5 = pd.read_csv(RESULTS / "m5-program-hierarchy.csv")
    p1 = m5[m5["tier"] == "P1_Clean"].copy()
    p1 = p1.rename(columns={"gene": "mouse_gene_symbol"})

    dev_genes = set(p1d["mouse_gene_symbol"].astype(str))
    p1m_genes = set(p1m["mouse_gene_symbol"].astype(str))
    p1_genes = set(p1["mouse_gene_symbol"].astype(str))
    dev0_genes = set(p0d["mouse_gene_symbol"].astype(str))
    p0m_genes = set(p0m["mouse_gene_symbol"].astype(str))
    dev_dir = dict(zip(p1d["mouse_gene_symbol"].astype(str), p1d["direction"]))
    p1m_dir = dict(zip(p1m["mouse_gene_symbol"].astype(str), p1m["direction"]))
    p1_dir = dict(zip(p1["mouse_gene_symbol"].astype(str), p1["direction"]))

    # --- Tested-gene universes ---
    dev_tested = load_tested_genes("followup-hyperfunction-dev-de_*.csv")
    p1m_tested = load_tested_genes("followup-mature-p1m-de_*.csv")
    universe_p1m = dev_tested & p1m_tested
    universe_p1 = set(dev_tested)
    chrom_df = pd.read_csv(REF_DIR / "mouse-gene-chromosomes.csv").set_index(
        "mouse_gene_symbol"
    )
    biotypes = chrom_df["gene_biotype"].to_dict()
    clean_universe_p1m = {
        g for g in universe_p1m if is_clean_gene(g, biotypes)
    }
    clean_universe_p1 = {
        g for g in universe_p1 if is_clean_gene(g, biotypes)
    }
    print(
        f"Dev tested genes: {len(dev_tested)}; P1m tested genes: "
        f"{len(p1m_tested)}; overlap universe (P1d vs P1m): "
        f"{len(universe_p1m)}; clean overlap universe: "
        f"{len(clean_universe_p1m)}; clean dev universe (P1d vs P1): "
        f"{len(clean_universe_p1)}",
        flush=True,
    )

    # --- Family B: signature overlap and direction ---
    family_b_rows = []

    def overlap_test(sig_a, sig_b, universe, label_a, label_b):
        a_in = sig_a & universe
        b_in = sig_b & universe
        observed = len(a_in & b_in)
        expected = len(a_in) * len(b_in) / len(universe) if universe else float("nan")
        fold = observed / expected if expected else float("nan")
        p = hypergeom_enrichment_p(observed, len(universe), len(b_in), len(a_in))
        family_b_rows.append(
            {
                "family": "B",
                "test": f"{label_a} vs {label_b} overlap",
                "universe_n": len(universe),
                "n_signature_a": len(a_in),
                "n_signature_b": len(b_in),
                "observed_overlap": observed,
                "expected_overlap": expected,
                "fold_enrichment": fold,
                "p_value": p,
                "q_value_bh": np.nan,
            }
        )
        return observed

    def direction_test(sig_a, sig_b, dir_a, dir_b, label_a, label_b):
        shared = sorted(sig_a & sig_b)
        same = sum(1 for g in shared if dir_a[g] == dir_b[g])
        reverse = len(shared) - same
        p = binom_two_sided(same, len(shared), 0.5)
        family_b_rows.append(
            {
                "family": "B",
                "test": f"{label_a} vs {label_b} direction agreement",
                "universe_n": len(shared),
                "n_signature_a": same,
                "n_signature_b": reverse,
                "observed_overlap": same,
                "expected_overlap": len(shared) / 2 if shared else float("nan"),
                "fold_enrichment": np.nan,
                "p_value": p,
                "q_value_bh": np.nan,
            }
        )
        return shared, same, reverse

    overlap_test(dev_genes, p1m_genes, universe_p1m, "P1d", "P1m")
    shared_p1m, same_p1m, rev_p1m = direction_test(
        dev_genes, p1m_genes, dev_dir, p1m_dir, "P1d", "P1m"
    )
    overlap_test(dev_genes, p1_genes, universe_p1, "P1d", "P1")
    shared_p1, same_p1, rev_p1 = direction_test(
        dev_genes, p1_genes, dev_dir, p1_dir, "P1d", "P1"
    )
    # Secondary: raw tiers.
    overlap_test(dev0_genes, p0m_genes, universe_p1m, "P0d", "P0m")
    shared_p0m, same_p0m, rev_p0m = direction_test(
        dev0_genes, p0m_genes,
        dict(zip(p0d["mouse_gene_symbol"].astype(str), p0d["direction"])),
        dict(zip(p0m["mouse_gene_symbol"].astype(str), p0m["direction"])),
        "P0d", "P0m",
    )
    family_b = pd.DataFrame(family_b_rows)
    family_b["q_value_bh"] = bh_adjust(family_b["p_value"].tolist())
    family_b.to_csv(RESULTS / "followup-hyperfunction-overlap-tests.csv", index=False)
    print(family_b.to_string(index=False), flush=True)

    # --- Family C: prespecified mTOR and growth programs ---
    gene_sets = pd.read_csv(RESULTS / "followup-hyperfunction-gene-sets.csv")
    family_c_rows = []
    program_rows = []
    for set_name, group in gene_sets.groupby("set", sort=True):
        set_genes = set(group["mouse_gene_symbol"].astype(str))
        source = group["source"].iloc[0]
        accession = group["source_accession"].iloc[0]
        for sig_genes, sig_dir, clean_universe, label in [
            (dev_genes, dev_dir, clean_universe_p1m, "P1d"),
            (p1m_genes, p1m_dir, clean_universe_p1m, "P1m"),
        ]:
            set_in_universe = set_genes & clean_universe
            sig_in_universe = sig_genes & clean_universe
            observed = len(set_in_universe & sig_in_universe)
            expected = (
                len(set_in_universe) * len(sig_in_universe) / len(clean_universe)
                if clean_universe else float("nan")
            )
            fold = observed / expected if expected else float("nan")
            p = hypergeom_enrichment_p(
                observed, len(clean_universe), len(set_in_universe), len(sig_in_universe)
            )
            n_up = sum(
                1 for g in (set_in_universe & sig_in_universe) if sig_dir[g] == "UP"
            )
            n_down = observed - n_up
            family_c_rows.append(
                {
                    "family": "C",
                    "test": f"{set_name} enrichment in {label}",
                    "gene_set": set_name,
                    "source": source,
                    "source_accession": accession,
                    "universe_n": len(clean_universe),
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
                    "n_set_genes_down_in_signature": n_down,
                    "genes_in_signature": ";".join(
                        sorted(set_in_universe & sig_in_universe)
                    ),
                    "up_genes_in_signature": ";".join(
                        sorted(
                            g for g in (set_in_universe & sig_in_universe)
                            if sig_dir[g] == "UP"
                        )
                    ),
                    "down_genes_in_signature": ";".join(
                        sorted(
                            g for g in (set_in_universe & sig_in_universe)
                            if sig_dir[g] == "DOWN"
                        )
                    ),
                }
            )
        # Direction agreement among set genes present in both signatures.
        set_in_both = sorted(
            (set_genes & clean_universe_p1m) & dev_genes & p1m_genes
        )
        same = sum(1 for g in set_in_both if dev_dir[g] == p1m_dir[g])
        reverse = len(set_in_both) - same
        if set_in_both:
            p_dir = binom_two_sided(same, len(set_in_both), 0.5)
        else:
            p_dir = float("nan")
        family_c_rows.append(
            {
                "family": "C",
                "test": f"{set_name} direction agreement P1d vs P1m",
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
                "signature": "P1d_vs_P1m_shared",
                "n_set_genes_total": len(set_genes),
                "n_set_genes_in_clean_universe": len(set_genes & clean_universe_p1m),
                "n_set_genes_in_signature": len(set_in_both),
                "n_set_genes_up_in_signature": same,
                "n_set_genes_down_in_signature": reverse,
                "genes_in_signature": ";".join(set_in_both),
                "up_genes_in_signature": ";".join(
                    g for g in set_in_both if dev_dir[g] == p1m_dir[g]
                ),
                "down_genes_in_signature": ";".join(
                    g for g in set_in_both if dev_dir[g] != p1m_dir[g]
                ),
            }
        )
    family_c = pd.DataFrame(family_c_rows)
    family_c["q_value_bh"] = bh_adjust(family_c["p_value"].tolist())
    family_c.to_csv(RESULTS / "followup-hyperfunction-mtor-growth-tests.csv", index=False)
    pd.DataFrame(program_rows).to_csv(
        RESULTS / "followup-hyperfunction-program-genes.csv", index=False
    )
    print(family_c.to_string(index=False), flush=True)

    # --- Summary ---
    end_time = utc_now()
    summary = {
        "model": MODEL,
        "test_start_utc": start_time,
        "test_end_utc": end_time,
        "test_duration_s": time.time() - start_clock,
        "p1d_total": len(dev_genes),
        "p1d_up": int(sum(1 for g in dev_genes if dev_dir[g] == "UP")),
        "p1d_down": int(sum(1 for g in dev_genes if dev_dir[g] == "DOWN")),
        "p0d_total": len(dev0_genes),
        "p1m_total": len(p1m_genes),
        "p1_total": len(p1_genes),
        "universe_p1d_vs_p1m": len(universe_p1m),
        "clean_universe_p1d_vs_p1m": len(clean_universe_p1m),
        "clean_universe_p1d_vs_p1": len(clean_universe_p1),
        "p1d_p1m_overlap": len(dev_genes & p1m_genes),
        "p1d_p1m_same_direction": same_p1m,
        "p1d_p1m_reverse_direction": rev_p1m,
        "p1d_p1_overlap": len(dev_genes & p1_genes),
        "p1d_p1_same_direction": same_p1,
        "p1d_p1_reverse_direction": rev_p1,
        "p0d_p0m_overlap": len(dev0_genes & p0m_genes),
        "p0d_p0m_same_direction": same_p0m,
        "p0d_p0m_reverse_direction": rev_p0m,
        "family_b_n_tests": len(family_b),
        "family_c_n_tests": len(family_c),
        "family_c_n_testable": int(family_c["p_value"].notna().sum()),
    }
    pd.DataFrame([summary]).to_csv(
        RESULTS / "followup-hyperfunction-summary.csv", index=False
    )
    print(f"Hyperfunction test finished {end_time}", flush=True)
    print(pd.Series(summary).to_string(), flush=True)


if __name__ == "__main__":
    main()
