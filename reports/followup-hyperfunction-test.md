# Hyperfunction test: does the developmental program continue into aging?

## Question

Hyperfunction theory holds that growth programs keep running after
development ends, so aging is continued development. If that is true in
mouse single-cell RNA data, the genes that change during development
(young to mature) should keep moving in the same direction during aging
(mature to old), and the growth program (mTOR signaling and cell growth)
should be over-represented in both the developmental and the aging
signatures.

This test builds a pure developmental signature and compares it to the
mature-to-old signature. It does not edit the manuscript. The headline
decision comes after Reza sees the result.

## Design

1. Developmental signature (P1d): 3-month young mice versus 18-month
   mature mice. The derivation mirrors the P1m derivation exactly
   (scripts/run_mature_p1m_derivation.py) so the two signatures are
   comparable: PyDESeq2, design sex plus age group, same eligibility
   (at least 3 mice and at least 50 cells on both sides per unit), same
   floor-10 rule (at least 3 mice per age each contributing at least 10
   cells), uniform BH (independent_filter=False) with an independent BH
   recomputation, FDR below 0.05, absolute log2 fold change at least
   0.25, same clean-gene filters (remove Gm, -ps, and Rik labels,
   non-protein-coding or unknown biotypes, ribosomal and mitochondrial
   prefixes, Rn45s, lung immune Mgp and Col3a1, kidney Ins1 and Ins2).
   Positive log2FC means higher at 18m than at 3m, that is, up during
   development and maturation. Animals aged 1m, 21m, 24m, or 30m are
   excluded.
2. The signature is built only from the 36 units that were eligible for
   the mature P1m derivation (11 kidney, 12 lung, 13 marrow), where they
   are eligible for the 3m versus 18m contrast, so the developmental and
   mature-to-old signatures cover the same unit set.
3. Comparison: overlap (hypergeometric test, observed versus expected
   under chance) and direction agreement (binomial test against 50
   percent chance) of P1d against P1m, and against P1 for completeness.
   The raw tiers (P0d versus P0m) are a secondary check.
4. Prespecified mTOR and growth program test. The gene sets were fixed
   before any enrichment result was computed, from standard sources:
   KEGG mTOR signaling pathway (mmu04150, 158 mouse genes) and Gene
   Ontology cell growth (GO:0016049, descendants included, 135 mouse
   genes), both retrieved 2026-11-29 and recorded in
   results/followup-hyperfunction-gene-sets.csv. The test asks whether
   those genes are enriched in P1d and in P1m, and whether the set genes
   present in both signatures move in the same direction.

## The developmental signature (P1d)

1. Units: 163 evaluated for 3m versus 18m; 17 eligible overall. Within
   the 36-unit P1m set, 15 are eligible: 8 kidney and 7 lung, and 0
   marrow. The 21 ineligible P1m units are 13 marrow (all have only 2
   3m mice, need at least 3), 5 lung, and 3 kidney. Marrow has no
   developmental signature here because only 2 of the 3m mice
   contributed marrow cells. This is the main limitation of the test
   (see Caveats).
2. Floor-10 units: 11 of the 15 eligible units pass the floor-10 rule.
3. Sex composition: source 3m mice are 2 female and 5 male (7 mice);
   source 18m mice are 2 female and 2 male (4 mice). Used in eligible
   units: 3m is 2 female and 4 male (6 mice); 18m is 2 female and 2
   male (4 mice). Sex was kept in the model in all 15 units and dropped
   in 0. Unlike P1m, the developmental contrast is not sex-confounded:
   both sexes are present on both sides.
4. Size: P1d has 119 genes (83 up, 36 down). P0d (unfiltered) has 181
   genes (129 up, 52 down). P1d maps to 99 human orthologs (71 up,
   28 down). For scale, P1m has 1,914 genes and P1 has 139 genes.
5. Composition: 92 P1d genes are first supported in kidney and 27 in
   lung. 89 are supported by kidney only, 27 by lung only, and 3 by
   both. 108 genes are significant in exactly 1 unit, 7 in 2 units,
   3 in 3 units, and 1 in 4 units. The top unit is kidney proximal
   convoluted tubule epithelial cells (53 P0d genes, 50 uniform-BH
   genes before cleaning).
6. Positive controls in the top unit: Cdkn2a is untestable (absent
   after the total-count filter). Spp1 is up (log2FC 0.304, p 0.012,
   FDR 0.65, not significant). Apoe is up (not significant). Igfbp3
   is down (not significant). Lgals3 is up (log2FC 0.967, p 0.056,
   not significant). No control is significant in the top
   developmental unit, which is expected: these are aging genes, not
   developmental genes.
7. BH recomputation passed in all 15 units (max discrepancy 2.2e-16,
   tolerance 1e-10). Orientation passed: positive log2FC means up from
   3m to 18m (example: Spp1 in kidney proximal convoluted tubule,
   log2FC 0.304).

## Overlap and direction (Family B)

Universe: 14,278 genes tested in both derivations (14,339 tested in the
developmental derivation, 15,331 in the P1m derivation). The clean
universe (genes that can appear in a cleaned signature) is 11,858.

1. P1d versus P1m overlap: observed 51 genes, expected 15.6 under
   chance, fold 3.27, p 8.7e-16, q 1.3e-15. The overlap is highly
   significant. Developmental genes are over-represented in the
   mature-to-old signature.
2. P1d versus P1m direction agreement (the key hyperfunction number):
   of the 51 shared genes, 24 move in the same direction and 27
   reverse. Expected 25.5 under 50 percent chance. Binomial p 0.78,
   q 0.78. Not significant. Direction agreement is exactly chance.
   Hyperfunction predicts the developmental genes keep moving the same
   direction in aging. They do not.
3. P1d versus P1 overlap: observed 119 genes, expected 1.1, fold
   104.7, p 3.0e-276, q 1.8e-275. All 119 P1d genes are in P1. The
   developmental signature is entirely contained in the young-to-old
   signature.
4. P1d versus P1 direction agreement: 119 shared, 119 same direction,
   0 reverse. Binomial p 5.9e-16, q 1.2e-15. Every developmental gene
   moves the same direction in P1 as in P1d. This validates the
   derivation: P1 captures the developmental component, with no sign
   errors.
5. Raw tiers (secondary): P0d versus P0m overlap is 91 genes
   (expected 32.1, fold 2.84, p 9.8e-24, q 3.0e-23), also enriched.
   P0d versus P0m direction is 40 same and 51 reverse (p 0.29,
   q 0.35), also chance. The cleaned-tier result is not an artifact
   of the clean-gene filtering.

## mTOR and growth programs (Family C)

Universe: the clean universe of 11,858 genes. The KEGG mTOR set has
126 genes in this universe (of 158 total); the GO cell growth set has
99 (of 135 total). The two sets share 5 genes.

1. KEGG mTOR signaling in P1d: 0 genes observed, 1.26 expected,
   fold 0, p 1.0, q 1.0. The developmental signature contains no mTOR
   pathway gene at all.
2. KEGG mTOR signaling in P1m: 17 genes observed, 19.9 expected,
   fold 0.85, p 0.80, q 1.0. Not enriched. The aging signature has
   fewer mTOR genes than chance expects. The 17 genes are Atp6v1b2,
   Ddit4, Eif4ebp1, Gsk3b, Igf1r, Lpin2, Map2k1, Pdpk1, Pik3r1,
   Prkcb, Raf1, Rhoa, Rragd, Slc3a2, Slc7a5, Stradb, and Tnfrsf1a.
   10 are up and 7 are down in P1m, so even within the pathway there
   is no consistent direction. The central gene Mtor itself is not in
   P1m.
3. GO cell growth in P1d: 0 genes observed, 0.99 expected, fold 0,
   p 1.0, q 1.0. The developmental signature contains no cell growth
   gene.
4. GO cell growth in P1m: 13 genes observed, 15.6 expected, fold
   0.83, p 0.80, q 1.0. Not enriched. The 13 genes are Akap13, App,
   Aurka, Bin3, Bsg, Cd2ap, Cpne1, Cyfip2, Gsk3b, Gusb, Itga4, Spg21,
   and Zeb2. 7 are up and 6 are down in P1m, again with no consistent
   direction.
5. Direction agreement for the programs: untestable. No set gene is
   present in both P1d and P1m (because P1d has none), so there is no
   shared set gene on which to test direction. These two tests are
   excluded from the BH family; the family has 4 testable tests.

## Verdict: against a simple hyperfunction story

The test does not support hyperfunction as a simple organism-wide
transcriptomic story. Three findings point the same way.

1. The developmental genes are over-represented in the aging
   signature (51 genes, 3.3-fold, p 8.7e-16), so the same genes are
   involved in both periods. But involvement is not continuation.
2. The direction is not preserved: 24 same versus 27 reverse, exactly
   chance (p 0.78). If growth programs kept running the same way into
   old age, the shared genes should mostly move in the same direction.
   They do not. The raw tiers agree (40 same versus 51 reverse,
   p 0.29).
3. The growth program itself is not enriched in either signature. The
   developmental signature has zero mTOR and zero cell growth genes.
   The aging signature has fewer mTOR and cell growth genes than chance
   expects (17 versus 19.9, 13 versus 15.6), and the ones it has are
   split in direction (10 up and 7 down for mTOR, 7 up and 6 down for
   cell growth). The central gene Mtor is not in the aging signature.

This does not refute every form of hyperfunction. It refutes the simple
version in which the developmental growth program, read out in RNA,
continues in the same direction into old age across the mouse. A
tissue-specific version, or a protein-level rather than RNA-level
version, is not ruled out by this test.

## Caveats

1. Tissue mismatch (the main limitation). P1d is kidney and lung only
   (0 marrow units eligible, because only 2 of the 3m mice contributed
   marrow cells). P1m is 94 percent marrow-only (1,803 of 1,914 genes
   supported only by marrow). So the direction test compares a
   kidney and lung developmental signature to a marrow-dominated aging
   signature. A gene can legitimately reverse direction between tissues
   for tissue-specific reasons, not because hyperfunction is false.
   A clean within-tissue test is not possible in this dataset for
   marrow, which is where P1m lives. The verdict is therefore
   "against a simple hyperfunction story", not a definitive refutation.
2. Size and unit count. P1d (119 genes, 11 floor-10 units) is much
   smaller than P1m (1,914 genes, 34 floor-10 units). Part of the size
   gap is the unit count, not biology. The overlap and direction tests
   account for signature sizes through the hypergeometric and binomial
   nulls, so they are valid, but the raw "P1m is 14 times the size of
   P1" framing needs the unit-count caveat. P1d (119) is similar in
   size to P1 (139), which is consistent with P1 capturing the
   developmental component.
3. P1m sex confound. All four 30-month mice are male, so P1m is
   sex-confounded. P1d is not (both sexes on both sides, sex kept in
   all 15 units). The direction comparison could be affected if P1m
   directions partly reflect sex rather than age. The confound would
   have to systematically reverse developmental directions to explain
   the 24 versus 27 split, which is speculative, but it is a real
   limitation.
4. Power of the program test for P1d. The expected mTOR overlap in
   P1d is only 1.26 genes and for cell growth only 0.99, so observing
   0 is consistent with chance and is not strong evidence of
   depletion. The P1m program test is well-powered (expected about 20
   mTOR and about 16 cell growth genes) and clearly shows no
   enrichment.
5. Power of the direction test. With 51 shared genes, the binomial
   test can detect a strong directional bias (for example, 40 of 51
   same-direction would give p about 0.0005). 24 versus 27 is squarely
   null, so a strong same-direction effect is ruled out. A weak effect
   is not.
6. The 3m group is small: 6 mice used (2 female, 4 male) against 4
   18m mice (2 female, 2 male). The design adjusts for sex, but the
   mouse count is low.

## Multiple-testing families

Families stated before any result was computed.

1. Family A (derivation): per-unit differential expression, BH within
   each unit, FDR below 0.05. Applied in the derivation script, the
   same as P1m.
2. Family B (signature overlap and direction): 6 tests. P1d versus
   P1m overlap and direction, P1d versus P1 overlap and direction,
   and the two secondary raw-tier tests (P0d versus P0m overlap and
   direction). BH across the 6. Significant q values: P1d versus P1m
   overlap (q 1.3e-15), P1d versus P1 overlap (q 1.8e-275), P1d
   versus P1 direction (q 1.2e-15), P0d versus P0m overlap
   (q 3.0e-23). Null: both direction tests for P1m and P0m.
3. Family C (mTOR and growth programs): 6 tests named, 4 testable.
   For each of the 2 prespecified sets: enrichment in P1d, enrichment
   in P1m, direction agreement among set genes in both signatures.
   The 2 direction tests are untestable (no shared set gene) and are
   excluded from the BH family. BH across the 4 testable tests. All
   q values are 1.0. No program test is significant.

## What this means for a headline

Hyperfunction cannot be a headline: the test is against it. The
headline-ready finding here is the negative one, and it is already
partly in the paper. The mature-to-old signature is not a continuation
of the developmental program: developmental genes are over-represented
in aging but reverse direction as often as they continue (24 same,
27 reverse), and the mTOR and cell growth programs are not enriched in
either signature. The positive validation is that the developmental
signature is entirely contained in P1 (119 of 119 genes, same
direction), which confirms P1 captures the developmental component.
Whether any of this becomes a headline is Reza's call; no manuscript
file was changed.

## Files

Derivation script: scripts/run_hyperfunction_dev_derivation.py.
Test script: scripts/run_hyperfunction_test.py.
Prespecified gene sets: results/followup-hyperfunction-gene-sets.csv
(KEGG mmu04150, 158 genes; GO:0016049, 135 genes; retrieved
2026-11-29).
Developmental signature: results/followup-hyperfunction-dev-p1d-genes.csv
(119 genes), results/followup-hyperfunction-dev-p0d-genes.csv (181
genes).
Per-unit DE: results/followup-hyperfunction-dev-de_*.csv (15 units).
Eligibility: results/followup-hyperfunction-dev-eligibility.csv.
Unit ranking and BH check:
results/followup-hyperfunction-dev-unit-ranking.csv,
results/followup-hyperfunction-dev-bh-check.csv.
Positive controls and orientation:
results/followup-hyperfunction-dev-positive-controls.csv,
results/followup-hyperfunction-dev-orientation-check.csv.
Overlaps: results/followup-hyperfunction-dev-p1d-p1m-overlap.csv,
results/followup-hyperfunction-dev-p1d-p1-overlap.csv.
Test results: results/followup-hyperfunction-overlap-tests.csv,
results/followup-hyperfunction-mtor-growth-tests.csv,
results/followup-hyperfunction-program-genes.csv,
results/followup-hyperfunction-summary.csv,
results/followup-hyperfunction-dev-summary.csv.
Branch: hyperfunction-test (from master 2fab807, which includes the
completed jargon trim and README refresh; the task named cc450d4, but
master had moved by the time this branch was created).
