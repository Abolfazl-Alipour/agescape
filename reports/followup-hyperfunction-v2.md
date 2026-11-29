# Hyperfunction test v2: same cell type across ages, bulk and totality, other species

## Why v2 supersedes v1

The v1 test (branch hyperfunction-test, report
reports/followup-hyperfunction-test.md) compared a kidney and lung
developmental signature (P1d, 119 genes, 0 marrow units) to a
marrow-dominated aging signature (P1m, 1,914 genes, 94 percent
marrow-only). That comparison mixes tissues. A gene can reverse
direction between tissues for tissue-specific reasons, not because
hyperfunction is false. Reza ordered the fix: "It has to be either in
bulk and totality or in the same cell type tracked across ages." And:
"If we can do it in other species it is great too."

V2 does exactly that, in three arms.

1. Arm A (mouse, primary): the same cell type tracked across ages.
   For each cell type eligible for both the developmental contrast
   (3-month versus 18-month) and the aging contrast (18-month versus
   30-month), both signatures are derived in that same unit with the
   same method, and directions are compared within each unit.
2. Arm B (mouse): bulk and totality. For each tissue, all cells are
   pooled into a pseudobulk per mouse, and the developmental and aging
   signatures are derived at the bulk level.
3. Arm C (other species): the same two designs in human (Yazar blood
   cell types and GTEx bulk tissues) and worm (Gao atlas tissues),
   where the data allow a young versus mature versus old contrast.
   Fly is not feasible (see Feasibility).

V1 is superseded as a comparison design, not as a derivation. The v1
derivation method is reused exactly so v2 is comparable: PyDESeq2,
design sex plus age group, eligibility at least 3 donors and at least
50 cells on both sides per unit, floor-10 rule (at least 3 donors per
age each contributing at least 10 cells), uniform BH
(independent_filter=False) with an independent BH recomputation, FDR
below 0.05, absolute log2 fold change at least 0.25, same clean-gene
filters (remove Gm, -ps, and Rik labels, non-protein-coding or unknown
biotypes, ribosomal and mitochondrial prefixes, Rn45s, lung immune Mgp
and Col3a1, kidney Ins1 and Ins2). The donor (mouse, human donor, worm
sample) is the inferential unit, never the cell. V1 numbers are cited
below only to show what the design change does to the answer.

## Design

1. Contrasts. Mouse: developmental is 3-month versus 18-month,
   aging is 18-month versus 30-month. Human Yazar: young 20 to 39
   years versus mature 40 to 59 years (developmental), mature versus
   old 60 years and older (aging); donors younger than 20 excluded.
   Human GTEx bulk: young 20 to 29 versus mature 40 to 49 plus 50 to
   59 (developmental), mature versus old 70 to 79 (aging); donors aged
   30 to 39 and 60 to 69 excluded as intermediate bins. Worm: young
   day 1 versus mature day 6 (developmental), mature day 6 versus old
   day 14 (aging); day 12 excluded as intermediate.
2. Pooled direction tests, pre-specified before any result was
   computed. PRIMARY: unique-gene pooled count. Each gene significant
   in both contrasts in at least one primary unit gets one vote. Its
   developmental direction is the sign of its mean log2FC across
   primary units where it is significant in the developmental
   contrast; its aging direction is the sign of its mean aging log2FC
   across primary units where it is significant in the aging contrast.
   Same when the signs agree. Binomial two-sided test against 50
   percent. SECONDARY: unit-gene-pair pooled count (every unit-gene
   pair significant in both contrasts in that unit gets one vote).
   SECONDARY: unique-gene majority vote (each gene gets one vote from
   the majority of its unit-gene pairs; ties broken by the
   mean-log2FC rule). The primary count is the one the verdict rests
   on; the two secondary counts show whether the answer depends on
   how multi-unit genes are combined.
3. Primary units are units eligible for both contrasts that also pass
   the floor-10 rule in both contrasts. Sensitivity-only units
   (eligible for both but failing floor-10 in at least one contrast)
   are reported descriptively only and are excluded from every BH
   family and from the pooled tests. GTEx bulk has no cells, so the
   floor-10 rule has no analogue there and every eligible tissue is
   primary.
4. Prespecified mTOR and growth program check, per arm and per
   species. The sets are KEGG mTOR signaling and Gene Ontology cell
   growth (GO:0016049). Mouse reuses the v1 sets (KEGG mmu04150, 158
   genes; GO, 135 genes). Other species use species-appropriate sets
   retrieved from standard sources and recorded in
   results/followup-hyperfunction-v2-gene-sets.csv: human KEGG
   hsa04150 (158 genes) and GO (400 genes after cleaning), worm KEGG
   cel04150 (80 genes) and GO (88 genes after cleaning), fly KEGG
   dme04150 (100 genes) and GO (150 genes; fly not tested). The test
   asks whether each program is enriched in the developmental pooled
   signature, enriched in the aging pooled signature, and whether its
   shared genes move in the same direction.

## Multiple-testing families

Families stated before any result was computed, per arm and per
species (each species is its own family set; no BH is run across
species).

1. Family A (derivation): per-unit differential expression, BH within
   each unit, FDR below 0.05. Applied in the derivation scripts.
2. Family B1 (overlap): per-unit hypergeometric overlap tests for
   primary units plus one pooled-union overlap test (developmental
   pooled union versus aging pooled union). BH across the tests.
3. Family B2 (direction): per-unit binomial direction tests for
   primary units with at least 1 shared gene, plus the 3 pooled
   direction tests (unique-gene mean-log2FC primary, unit-gene-pair,
   unique-gene majority vote). BH across these tests.
4. Family C (mTOR and growth programs): for each of the 2
   prespecified sets: enrichment in the developmental pooled
   signature, enrichment in the aging pooled signature, direction
   agreement among set genes in both pooled signatures. 6 tests named;
   BH across the testable ones. A direction test with no shared set
   gene is untestable and excluded from the BH family.

## Feasibility

Checked first, before any derivation, with
scripts/check_hyperfunction_v2_feasibility.py
(results/followup-hyperfunction-v2-feasibility.csv, 274 rows).
Eligibility uses the same rules in every arm: at least 3 donors (or
samples, or mice) and at least 50 cells on both sides of a contrast,
and the floor-10 rule. A unit qualifies only when it is eligible for
both contrasts.

1. Mouse single cell (Arm A): 15 units eligible for both contrasts
   (8 kidney, 7 lung, 0 marrow); 11 pass floor-10 in both. Marrow
   fails because only 2 3-month mice contributed marrow cells. Two
   further developmental-eligible units (Lung fibroblast of lung,
   Lung adventitial cell) are not in the P1m unit set.
2. Mouse bulk (Arm B): 16 tissues probed, 2 eligible for both
   contrasts: Kidney (mice 3m 3, 18m 3, 30m 4) and Lung (4, 4, 4).
   All other tissues fail at least one contrast, including Marrow (2
   3-month mice), Bladder (1 18-month mouse, 0 30-month), Liver (1
   18-month mouse), Spleen (2 3-month, 2 18-month), Limb Muscle (2
   3-month, 2 30-month).
3. Human Yazar blood: 29 cell types probed, of which 28 are real cell
   types and 1 is the doublet label "peripheral blood mononuclear
   cell" (not a real cell type). The derivation evaluates 28 cell
   types: 25 eligible for both contrasts on the donor and cell-count
   rule (at least 3 donors and at least 50 cells on both sides), and
   19 of those pass floor-10 in both and are primary. The 6
   sensitivity-only units (eligible but failing floor-10 in at least
   one contrast) are platelet, hematopoietic precursor cell,
   plasmacytoid dendritic cell, double negative thymocyte,
   CD4-positive alpha-beta T cell, and innate lymphoid cell. Donors:
   young 103, mature 193, old 680; 5 donors younger than 20 excluded.
   The 19 primary units are: natural killer cell, memory B cell,
   naive B cell, gamma-delta T cell, regulatory T cell, transitional
   stage B cell, naive thymus-derived CD4-positive alpha-beta T cell,
   naive thymus-derived CD8-positive alpha-beta T cell, central memory
   CD4-positive alpha-beta T cell, effector memory CD4-positive
   alpha-beta T cell, central memory CD8-positive alpha-beta T cell,
   effector memory CD8-positive alpha-beta T cell, CD4-positive
   alpha-beta cytotoxic T cell, CD16-negative CD56-bright natural
   killer cell human, mucosal-associated invariant T cell, plasmablast,
   conventional dendritic cell, CD14-positive monocyte, CD14-low
   CD16-positive monocyte. Ineligible for both contrasts: erythrocyte
   (37 young cells), CD8-positive alpha-beta T cell (38 young cells),
   dendritic cell (19 young cells, 34 mature cells).
4. Human GTEx bulk: 49 tissues probed, 37 eligible for both contrasts
   under the donor rule (at least 3 donors per age group). This run
   derives only the repo's established GTEx Track 2 primary tissue
   subset (Whole Blood, Muscle Skeletal, Lung, Kidney Cortex, Ovary,
   Testis); Kidney Cortex does not qualify (only 1 young donor), so 5
   tissues are derived and 10 fits run. The other 32 eligible tissues
   are listed in the feasibility file and remain a follow-up, not a
   silent exclusion.
5. Fly AFCA: NOT feasible as designed. Ages present are 5, 30, 50, 70
   days in both head and body files, but the AFCA dataset itself has
   only ages 30, 50, 70; age 5 cells belong only to the original Fly
   Cell Atlas (FCA) dataset in the same files. Using FCA age 5 as the
   young group would confound dataset with age. Result: 0 of 162 AFCA
   units eligible for both contrasts (young group 0 samples in every
   unit). Fly is not forced.
6. Worm Gao atlas: feasible. 16 tissues probed, 9 eligible for both
   contrasts: ARSC, Embroynic_cells, Germline, Hypodermis, Intestine,
   Muscle, Neuron, Pharynx, Vulva_uterus. Age comes from orig.ident:
   donor N2D1 is day 1, N2D6 day 6, N2D12 day 12, N2D14 day 14, with
   R and R2 suffixes as replicate samples (12 normal samples).
   Ineligible: Coelomocyte (0 old samples with at least 10 cells),
   Excretory_gland_cell_and_DTC, Glia, Gonadal_sheath_cell,
   Spermatheca, Sperms, Uterine_seam_cell. Caveat: sequencing platform
   is confounded with age (day 1 mean platform_nextseq 0.0, all
   non-NextSeq; day 6 0.524, day 12 0.683, day 14 0.558), so platform
   is included as a covariate in the worm derivation (see Arm C worm).

## Gene sets for other species

Retrieved with scripts/fetch_hyperfunction_v2_gene_sets.py (KEGG via
rest.kegg.jp, GO via QuickGO, descendants included, protein products
only, paginated at limit 100). Results recorded in
results/followup-hyperfunction-v2-gene-sets.csv (1,679 rows),
validation in
results/followup-hyperfunction-v2-gene-sets-validation.csv.

1. KEGG mTOR signaling: mouse mmu04150 158 genes (exact match to v1,
   158 of 158, 0 only in either set), human hsa04150 158 genes, fly
   dme04150 100 genes, worm cel04150 80 genes.
2. GO cell growth GO:0016049: mouse 545 genes, human 400 genes after
   cleaning (435 before), fly 150 genes, worm 88 genes after cleaning
   (90 before). Cleaning drops QuickGO symbols that are UniProt
   accessions rather than gene symbols (35 human, 2 worm), checked
   against the GENCODE v26 gene-symbol list (human) and the Ensembl
   WBcel235 gene-symbol list (worm).
3. Discrepancy, recorded plainly: the v1 mouse GO set has 135 genes
   and could not be reproduced from QuickGO under any tested scope
   (descendants plus protein gives 545 mouse genes, overlap with v1
   133, 412 only in the fetched set, 2 only in v1, and the 2 are mouse
   microRNA mmu-mir-124 precursor names, not protein symbols; exact
   term scope gives 0 genes; non-IEA evidence gives 538 genes, overlap
   132; experimental evidence only gives 209 genes, overlap 98). The
   v1 report does not record its GO retrieval method beyond "standard
   sources". Decision: v2 mouse tests reuse the v1 135-gene GO set, as
   ordered; human, fly, and worm use the QuickGO sets. The mouse GO
   set and the other-species GO sets therefore come from different
   retrieval methods, and their sizes are not directly comparable;
   each enrichment test is valid within its own species because it is
   tested against that species' own universe.

## Arm A: same cell type tracked across ages (mouse)

Script: scripts/run_hyperfunction_v2_arm_a.py. It re-reads the v1
developmental DE files and the P1m DE files, applies the same
significance and clean-gene rules per unit, and refits no DE.

1. Units: 15 eligible for both contrasts; 11 primary (floor-10 in
   both); 4 sensitivity only (Kidney epithelial cell of proximal
   tubule, Lung B cell, Lung CD4-positive alpha-beta T cell, Lung
   bronchial smooth muscle cell), reported descriptively only and
   excluded from every BH family.
2. Pooled signatures: developmental pooled 119 genes (83 up, 36 down),
   aging pooled 80 genes (21 up, 59 down), pooled clean universe
   11,568 genes. The developmental pooled signature is the same 119
   genes as v1 P1d, as expected: it is the same derivation over the
   same units.
3. Overlap: pooled union overlap 17 genes versus 0.823 expected,
   fold 20.66, p 2.95e-18, q 2.66e-17. The overlap is far above chance.
   Per-unit overlap is significant in all 5 primary units with at
   least 1 shared gene (q 3.28e-07 to 1.87e-03). No per-unit direction
   test survives BH on its own (smallest q 0.125, Kidney proximal
   convoluted tubule, 0 of 5); the directional evidence is the pooled
   counts, not any single unit.
4. Direction (the key hyperfunction number): primary unique-gene
   mean-log2FC 3 same, 14 reverse, of 17, binomial p 0.0127,
   q 0.0339. Unit-gene-pair 0 same, 14 reverse, p 1.22e-04,
   q 9.77e-04. Unique-gene majority vote 0 same, 11 reverse,
   p 9.77e-04, q 0.00391. Per-unit direction: 5 primary units have at
   least 1 shared gene, and all 5 are 0 same (Kidney fenestrated cell
   0 of 1, Kidney collecting duct principal cell 0 of 3, Kidney distal
   convoluted tubule 0 of 2, Kidney loop of Henle thick ascending limb
   0 of 3, Kidney proximal convoluted tubule 0 of 5). The other 6
   primary units have 0 shared genes. Minimum same-direction count
   for p below 0.05 is 13 of 17; the observed count is 3.
5. The 11 unique shared genes are all reverse within-unit: Angptl4,
   Cebpb, Cebpd, Clu, Cyp2d9, Hsd11b2, Mt1, Mt2, Ndufs5, Spp1,
   Tnfrsf12a. Example spot check verified from the DE files: Mt2 in
   Kidney proximal convoluted tubule, developmental log2FC 1.212, FDR
   uniform 0.0104; aging log2FC -1.92, FDR uniform 0.00849. The pooled
   union has 17 genes because 6 more genes are shared only across
   different units (Apoe, Id2, Junb same; Id3, Rcan1, Stmn1 reverse),
   which is why the unique-gene mean-log2FC count is 3 same while the
   within-unit pair count is 0 same. This cross-unit mixing is a caveat
   for the unique-gene test; the within-unit pair test is the cleanest
   and is 0 of 14.
6. Programs (Family C): KEGG mTOR in developmental pooled 0 genes
   versus 1.286 expected, p 1.0, q 1.0; in aging pooled 1 gene versus
   0.864 expected, fold 1.157, p 0.582, q 1.0. GO cell growth in
   developmental pooled 0 versus 0.988 expected, p 1.0; in aging
   pooled 0 versus 0.664 expected, p 1.0. Both direction tests
   untestable (no shared set gene), excluded from BH; family has 6
   tests named, 4 testable. The mTOR and growth programs are absent
   from both pooled signatures.
7. Sex: kept in all 11 primary units in both contrasts (design sex
   plus age group in every primary unit). Caveat: the aging contrast
   group is still sex-confounded at the group level because all 30m
   mice are male (the P1m derivation asserted this), even though the
   sex term is kept in the model.

### Verdict Arm A: against hyperfunction

Stronger than v1, because the comparison is now within the same cell
type. The shared genes reverse direction: 0 of 14 within-unit pairs
agree, and the primary unique-gene count is 3 same versus 14 reverse
(p 0.0127). The mTOR and growth programs are absent from both pooled
signatures. This is the clean within-cell-type test Reza ordered, and
it goes against hyperfunction in mouse kidney and lung cell types.

## Arm B: bulk and totality (mouse)

Derivation script: scripts/run_hyperfunction_v2_arm_b.py (34.6
seconds). Test script: scripts/run_hyperfunction_v2_arm_b_test.py.
Bulk clean-gene filter adapted at tissue level: Mgp and Col3a1
excluded from Lung bulk (Lung bulk contains immune cells), Ins1 and
Ins2 excluded from Kidney bulk. BH recomputation passed in both
contrasts, max discrepancy 2.22e-16.

1. Tissues: 16 evaluated, 2 eligible for both contrasts (Kidney,
   Lung), both pass floor-10 in both.
2. Signatures: developmental bulk P1 656 genes (339 up, 317 down),
   P0 837 genes (452 up, 385 down); aging bulk P1 248 genes (90 up,
   158 down), P0 299 genes (112 up, 187 down). Developmental top
   tissue Lung, aging top tissue Kidney. Developmental mice used: 3m
   2 female 4 male, 18m 2 female 2 male. Aging mice used: 18m 2 female
   2 male, 30m 0 female 4 male.
3. Per tissue. Kidney: developmental 136 clean significant, aging 166,
   shared 17 versus 1.820 expected, fold 9.34, p 2.89e-12,
   q 4.98e-12; direction 3 same, 14 reverse, p 0.0127, q 0.0636.
   Lung: developmental 535, aging 85, shared 12 versus 3.820
   expected, fold 3.14, p 3.94e-04, q 3.94e-04; direction 10 same, 2
   reverse, p 0.0386, q 0.0964. Pooled clean universe 12,908 genes.
4. Pooled: union overlap 42 genes versus 12.508 expected, fold 3.36,
   p 3.32e-12. Primary unique-gene mean-log2FC: 22 same, 20 reverse,
   of 42, p 0.878, q 0.878. Tissue-gene-pair: 13 same, 16 reverse, of
   29, p 0.711, q 0.878. Majority vote: 13 same, 16 reverse, of 29,
   p 0.711. Minimum same-direction count for p below 0.05 is 28 of 42;
   the observed count is 22.
5. Programs (Family C): GO cell growth in developmental pooled 12
   genes versus 5.598 expected, fold 2.144, p 0.0100, q 0.0502
   (borderline, not significant after BH across the 5 testable tests);
   in aging pooled 4 versus 2.133 expected, fold 1.876, p 0.165,
   q 0.413; direction 2 of 2 same, p 0.5, q 0.625 (n equals 2). KEGG
   mTOR in developmental pooled 6 versus 6.657 expected, fold 0.901,
   p 0.661, q 0.661; in aging pooled 3 versus 2.536 expected, fold
   1.183, p 0.467, q 0.625; direction untestable (0 shared set genes),
   excluded; family has 6 tests named, 5 testable. mTOR is not
   enriched in either bulk signature.

### Verdict Arm B: inconclusive at the pooled level, split by tissue

The pooled result is inconclusive for hyperfunction (22 same versus 20
reverse, p 0.878), but the two tissues disagree in opposite
directions: Kidney bulk reverses like Arm A (3 versus 14), Lung bulk
agrees (10 versus 2). The pooled null hides a tissue split. Neither
per-tissue direction test survives BH (Kidney q 0.0636, Lung
q 0.0964), so neither tissue alone is a significant directional
result after correction; the split is a pattern to note, not a verdict
per tissue. mTOR is not enriched in either bulk signature; GO cell
growth is nominally enriched only in the developmental bulk signature
and does not survive BH (q 0.0502).

## Arm C: other species

### Worm (Gao atlas)

Derivation script: scripts/run_hyperfunction_v2_arm_c_worm.py (133.1
seconds). Test script: scripts/run_hyperfunction_v2_arm_c_test.py
--species worm. Design adaptation: worms are hermaphrodites, so sex
has no variation and is dropped. Sequencing platform (NextSeq versus
other) is confounded with age, so platform_nextseq is included as a
covariate: design platform_nextseq plus age group when the design
matrix is full rank, otherwise age group only. Clean-gene filter,
worm adaptation: gene biotype from Ensembl WBcel235 release-110 must
be protein_coding; mitochondrially encoded genes removed by symbol
(MTCE prefix, atp-6, ctb-1, ctc-1 to ctc-3, nduo-1 to nduo-6);
ribosomal genes removed by symbol (rpl- and rps- prefixes). BH
recomputation passed in both contrasts, max discrepancy 2.22e-16.
PyDESeq2 warned that the residual degrees of freedom is less than 3
in several fits (3 samples per age group, 2 covariates); this is a
caveat on the dispersion estimates.

1. Tissues: 16 evaluated, 9 eligible for both contrasts, 9 pass
   floor-10 in both.
2. Signatures: developmental P1 1,853 genes (1,061 up, 792 down), P0
   2,225 genes (1,262 up, 963 down); aging P1 4,452 genes (2,444 up,
   2,008 down), P0 5,430 genes (2,838 up, 2,592 down). Developmental
   top tissue Hypodermis, aging top tissue Embroynic_cells. The aging
   signature is very large: 4,452 of 15,476 clean-universe genes
   (29 percent).
3. Overlap: pooled union overlap 769 genes versus 529.109 expected,
   fold 1.45, p 1.92e-37, q 1.73e-36. Per-tissue overlap is
   significant in 8 of 9 tissues (q 1.10e-16 to 1.93e-03); Pharynx has
   0 aging genes, so its overlap test is undefined.
4. Direction: primary unique-gene mean-log2FC 476 same, 293 reverse,
   of 769, binomial p 4.29e-11, q 2.36e-10. Unit-gene-pair 263 same,
   162 reverse, of 425, p 1.10e-06, q 4.04e-06. Unique-gene majority
   vote 200 same, 148 reverse, of 348, p 0.00618, q 0.00850. Minimum
   same-direction count for p below 0.05 is 413 of 769; the observed
   count is 476. Per tissue: ARSC 17 same, 1 reverse (p 1.45e-04,
   q 3.99e-04); Embroynic_cells 92 same, 19 reverse (p 1.12e-12,
   q 1.24e-11); Hypodermis 52 same, 26 reverse (p 0.00433,
   q 0.00795); Intestine 21 same, 4 reverse (p 9.11e-04,
   q 0.00200); Muscle 12 same, 8 reverse (p 0.503); Neuron 5 same, 1
   reverse (p 0.219); Vulva_uterus 0 same, 3 reverse (p 0.25, n equals
   3); Germline 64 same, 100 reverse (p 0.00610, q 0.00850), the one
   tissue that reverses significantly; Pharynx untestable (0 aging
   genes).
5. Programs (Family C, worm sets KEGG cel04150 80 genes, GO 88 genes
   after cleaning): KEGG mTOR in developmental pooled 8 genes versus
   9.195 expected, fold 0.870, p 0.715, q 0.715; in aging pooled 39
   versus 22.046 expected, fold 1.769, p 3.68e-05, q 1.10e-04. GO cell
   growth in developmental pooled 10 versus 10.150 expected, fold
   0.985, p 0.570, q 0.684; in aging pooled 46 versus 24.337 expected,
   fold 1.890, p 6.92e-07, q 4.15e-06. Direction: GO 4 of 5 same
   (p 0.375, q 0.684, n equals 5); mTOR 0 of 2 same (p 0.5, q 0.684,
   n equals 2). Family has 6 tests named, 6 testable. The programs
   are enriched in the aging signature but not in the developmental
   signature, and their direction tests are underpowered (n equals 5
   and 2).

### Verdict worm: direction supports hyperfunction, programs do not

The pooled direction supports hyperfunction in worm: 476 same versus
293 reverse (62 percent same, p 4.29e-11), and all three pooled counts
agree. But the support is not uniform: Germline reverses
significantly (64 same versus 100 reverse, p 0.00610), and the mTOR
and cell growth programs are enriched only in the aging signature,
not in the developmental signature, which is the opposite of the
hyperfunction program prediction (a growth program that runs in
development and keeps running in aging should be enriched in both).
The direction leg supports hyperfunction in worm; the program leg
does not. Caveats: the aging signature covers 29 percent of the clean
universe, so a large overlap and a same-direction majority can partly
reflect a broad aging shift rather than a specific continuation;
platform is confounded with age and is adjusted only as a covariate;
dispersion estimates rest on fewer than 3 residual degrees of freedom
in several fits.

### Human Yazar blood

Derivation script: scripts/run_hyperfunction_v2_arm_c_yazar.py (2,109.4
seconds). Test script: scripts/run_hyperfunction_v2_arm_c_test.py
--species yazar. Design adaptation: units are Yazar blood cell types;
donor is the inferential unit. Cell filtering reuses the repo's
established Yazar reconciliation (disease normal, assay 10x 3' v2,
suspension type cell, development stage ending in "-year-old stage",
doublet label "peripheral blood mononuclear cell" excluded).
Duplicate gene symbols (10 in the var table) are collapsed by summing
counts, so the gene key is the symbol throughout, matching the mouse
template and the GTEx arm. Clean-gene filter, human adaptation: gene
biotype must be protein_coding; symbols starting with RPL, RPS, or
MT- removed; empty symbols removed. BH recomputation passed in both
contrasts, max discrepancy 2.22e-16. Two bugs were found and fixed
during this run and are recorded in the script: the boolean mask was
built after the base-mask filter, so it was shorter than the AnnData
(1,248,849 kept cells of 1,248,980) and AnnData rejected it; and the
biotype was read from the var table's feature_biotype column, which is
the literal string "gene" for all 35,528 rows, so the clean filter
dropped every gene and the first run produced 0 P1 genes in both
contrasts. The biotype now comes from feature_type (the repo's own
convention), and symbols for the 10,194 genes whose feature_name is
just their Ensembl ID are resolved from GENCODE v26 (7,890 resolved).

1. Cell types: 28 evaluated, 25 eligible for both contrasts, 19 pass
   floor-10 in both and are primary. The 6 sensitivity-only units are
   platelet, hematopoietic precursor cell, plasmacytoid dendritic
   cell, double negative thymocyte, CD4-positive alpha-beta T cell,
   and innate lymphoid cell.
2. Signatures: developmental P1 120 genes (69 up, 51 down), P0 159
   genes (91 up, 68 down); aging P1 2,648 genes (2,294 up, 354 down),
   P0 4,041 genes (3,511 up, 530 down). Developmental top cell type
   naive thymus-derived CD4-positive alpha-beta T cell, aging top
   cell type naive thymus-derived CD8-positive alpha-beta T cell.
   Developmental donors used: young 57 female 46 male, mature 118
   female 75 male. Aging donors used: mature 118 female 75 male, old
   387 female 293 male. The developmental contrast in blood (20 to 39
   versus 40 to 59) is nearly null in most cell types: 11 of the 19
   primary units have 0 developmental significant genes.
3. Overlap: pooled union overlap 60 genes versus 21.637 expected,
   fold 2.77, p 1.33e-15, q 5.31e-15. Per unit: naive thymus-derived
   CD4-positive alpha-beta T cell shared 19 versus 1.324 expected,
   fold 14.35, p 3.38e-17, q 2.70e-16; effector memory CD4-positive
   alpha-beta T cell shared 2 versus 0.00877 expected, fold 228.06,
   p 3.01e-05, q 8.02e-05; central memory CD4-positive alpha-beta T
   cell shared 3 versus 0.176 expected, fold 17.05, p 6.79e-04,
   q 0.00136; effector memory CD8-positive alpha-beta T cell shared 1
   versus 0.0322 expected, p 0.0318, q 0.0509 (borderline, not
   significant after BH); naive thymus-derived CD8-positive alpha-beta
   T cell shared 4 versus 2.842 expected, fold 1.41, p 0.313,
   q 0.417. Pooled clean universe 14,686 genes.
4. Direction: primary unique-gene mean-log2FC 48 same, 12 reverse, of
   60, binomial p 3.18e-06, q 7.63e-06. Unit-gene-pair 29 same, 0
   reverse, of 29, p 3.73e-09, q 2.98e-08. Unique-gene majority vote
   27 same, 0 reverse, of 27, p 1.49e-08, q 5.96e-08. Minimum
   same-direction count for p below 0.05 is 39 of 60; the observed
   count is 48. Per unit: all 5 primary units with at least 1 shared
   gene are 100 percent same-direction (naive CD4 19 of 19,
   p 3.81e-06, q 7.63e-06; naive CD8 4 of 4, p 0.125; central memory
   CD4 3 of 3, p 0.25; effector memory CD4 2 of 2, p 0.5; effector
   memory CD8 1 of 1, p 1.0). Only the naive CD4 unit is significant
   on its own after BH. The within-unit pair agreement (29 of 29) is
   stronger than the unique-gene agreement (48 of 60), because 33 of
   the 60 unique shared genes are shared only across different cell
   types, where agreement is 23 same versus 10 reverse (70 percent)
   by the mean-log2FC rule, weaker than the within-unit pairs.
   Direction agreement holds within a cell type, not across cell
   types.
5. Programs (Family C, human sets KEGG hsa04150 158 genes, GO 400
   genes after cleaning): GO cell growth in developmental pooled 5
   genes versus 2.713 expected, fold 1.843, p 0.136, q 0.680; in aging
   pooled 52 versus 59.862 expected, fold 0.869, p 0.888, q 0.888;
   direction 0 of 2 same, p 0.5, q 0.888 (n equals 2). KEGG mTOR in
   developmental pooled 1 versus 1.111 expected, fold 0.900, p 0.674,
   q 0.888; in aging pooled 20 versus 24.522 expected, fold 0.816,
   p 0.871, q 0.888; direction untestable (0 shared set genes),
   excluded; family has 6 tests named, 5 testable. Neither program is
   enriched in either signature.

### Verdict Yazar: direction supports hyperfunction, programs do not

The direction leg supports hyperfunction in human blood, and perfectly
within cell type: 29 of 29 within-unit pairs agree, and all 5 units
with shared genes are 100 percent same-direction. The program leg does
not support it: neither mTOR nor cell growth is enriched in either
signature. Caveats: the developmental signature is small (120 genes)
and 11 of 19 primary units have no developmental genes at all, so the
direction result rests mostly on T cells, above all naive CD4 T cells
(19 of the 29 pairs); the aging signature is strongly up-skewed
(2,294 up versus 354 down).

### Human GTEx bulk

Derivation script: scripts/run_hyperfunction_v2_arm_c_gtex.py (391.3
seconds). Test script: scripts/run_hyperfunction_v2_arm_c_test.py
--species gtex. Design adaptation: bulk tissue per donor, so the
donor rule is the eligibility rule (at least 3 donors per age group);
the cell-based rules have no bulk analogue and do not apply. Duplicate
gene symbols are collapsed by summing counts, as in the repo's
prepare_counts_matrix, so the gene key is the symbol throughout.
Clean-gene filter, human adaptation: gene biotype from GENCODE v26
must be protein_coding; symbols starting with RPL, RPS, or MT-
removed; empty symbols removed. BH recomputation passed in both
contrasts, max discrepancy 2.22e-16. Two bugs were found and fixed
during this run and are recorded in the script: the SUBJID derivation
used a fixed 10-character slice of the SAMPID, which fails for the
5,093 of 17,382 RNASEQ samples whose SUBJID is 9 characters (the repo
loader's split-on-dash method is now used), and the SEX map used
string "1" and "2" while the mapped column is float 1.0 and 2.0 (the
map now compares numerically, 1 equals male, 2 equals female).

1. Tissues: 6 Track 2 tissues evaluated, 5 eligible for both contrasts
   (Whole Blood, Muscle Skeletal, Lung, Ovary, Testis); Kidney Cortex
   does not qualify (only 1 young donor). The other 32 eligible GTEx
   tissues were not run in this pass and remain a follow-up.
2. Signatures: developmental P1 8,071 genes (5,238 up, 2,833 down),
   P0 13,778 genes (9,380 up, 4,398 down); aging P1 1,936 genes (1,099
   up, 837 down), P0 3,337 genes (1,965 up, 1,372 down). Developmental
   top tissue Whole Blood, aging top tissue Muscle Skeletal.
   Developmental donors used: young 28 female 52 male, mature 150
   female 294 male. Aging donors used: mature 150 female 294 male,
   old 9 female 23 male. The old group is small (32 donors) and
   male-skewed; sex is kept in the model.
3. Overlap: pooled union overlap 1,184 genes versus 819.202 expected,
   fold 1.45, p 2.31e-69, q 5.77e-69. Per tissue: Muscle Skeletal
   shared 570 versus 220.542 expected, fold 2.58, p 3.27e-119,
   q 1.64e-118; Whole Blood shared 98 versus 48.315 expected, fold
   2.03, p 8.47e-15, q 1.41e-14; Lung shared 9 versus 5.062 expected,
   fold 1.78, p 0.0612, q 0.0765; Testis shared 0 versus 0.184
   expected, p 1.0; Ovary has 0 aging genes, so its overlap test is
   undefined. Pooled clean universe 19,074 genes.
4. Direction: primary unique-gene mean-log2FC 907 same, 277 reverse,
   of 1,184, binomial p 4.12e-15, q 4.94e-15. Unit-gene-pair 659 same,
   18 reverse, of 677, p 2.77e-15, q 4.94e-15. Unique-gene majority
   vote 651 same, 18 reverse, of 669, p 3.54e-15, q 4.94e-15. Minimum
   same-direction count for p below 0.05 is 627 of 1,184; the observed
   count is 907. Per tissue: Muscle Skeletal 555 same, 15 reverse
   (p 2.69e-15, q 4.94e-15); Whole Blood 96 same, 2 reverse
   (p 8.07e-16, q 4.84e-15); Lung 8 same, 1 reverse (p 0.0391,
   q 0.0391); Testis and Ovary have 0 shared genes. The within-tissue
   pair agreement (659 of 677, 97 percent) is stronger than the
   unique-gene agreement (907 of 1,184, 77 percent), because 515 of
   the 1,184 unique shared genes are shared only across different
   tissues, where agreement is 285 same versus 230 reverse (55
   percent) by the mean-log2FC rule, about chance. Direction agreement
   holds within a tissue, not across tissues.
5. Programs (Family C, human sets KEGG hsa04150 158 genes, GO 400
   genes after cleaning): GO cell growth in developmental pooled 213
   genes versus 168.410 expected, fold 1.265, p 3.56e-06,
   q 2.14e-05; in aging pooled 49 versus 40.397 expected, fold 1.213,
   p 0.0896, q 0.179; direction 27 of 36 same, p 0.00393, q 0.0118.
   KEGG mTOR in developmental pooled 64 versus 61.779 expected, fold
   1.036, p 0.385, q 0.577; in aging pooled 14 versus 14.819 expected,
   fold 0.945, p 0.630, q 0.755; direction 5 of 10 same, p 1.0,
   q 1.0. Family has 6 tests named, 6 testable. GO cell growth is
   enriched in the developmental signature and its shared genes move
   in the same direction; mTOR is not enriched in either signature.

### Verdict GTEx: direction supports hyperfunction, programs mixed

The direction leg supports hyperfunction in human bulk tissue, and
strongly within tissue: Muscle Skeletal 555 same versus 15 reverse,
Whole Blood 96 versus 2, Lung 8 versus 1, pooled pair 659 versus 18.
The program leg is mixed: GO cell growth is enriched in development
and its 36 shared genes agree in direction (27 of 36, p 0.00393), but
it is not enriched in aging, and mTOR is enriched in neither signature
and its 10 shared genes split 5 and 5. Caveats: the pooled result is
largely a Muscle Skeletal result (1,727 of the 1,936 aging genes, 555
of the 659 same-direction pairs); the developmental signature covers
42 percent of the clean universe (8,071 of 19,074 genes) and the old
group is only 32 donors; only 5 of the 37 eligible tissues were run.

### Fly AFCA

Not feasible. See Feasibility item 5. No test was run and no result
is claimed.

## Overall verdict

1. Mouse, same cell type (Arm A): against hyperfunction. Shared genes
   reverse direction within the same cell type (0 of 14 within-unit
   pairs agree), and the mTOR and growth programs are absent from both
   signatures.
2. Mouse, bulk (Arm B): inconclusive at the pooled level (22 same
   versus 20 reverse, p 0.878), with a tissue split underneath
   (Kidney reverses, Lung agrees). Neither tissue survives BH on its
   own.
3. Worm (Arm C): direction supports hyperfunction (476 same versus 293
   reverse, p 4.29e-11), but the programs are enriched only in aging,
   not in development, and Germline reverses. The worm result is a
   partial support, not a clean confirmation.
4. Human GTEx bulk (Arm C): direction supports hyperfunction (907
   same versus 277 reverse, p 4.12e-15; within-tissue pairs 659
   versus 18), driven mostly by Muscle Skeletal. Programs mixed: GO
   cell growth enriched in development with same-direction shared
   genes, mTOR enriched in neither signature.
5. Human Yazar blood (Arm C): direction supports hyperfunction (48
   same versus 12 reverse, p 3.18e-06; within-cell-type pairs 29
   versus 0), concentrated in T cells, above all naive CD4 T cells.
   Programs do not support it: neither mTOR nor cell growth is
   enriched in either signature.
6. Fly (Arm C): not feasible, no result.

The five completed arms do not agree. The mouse within-cell-type
test, which is the cleanest test of Reza's question, goes against
hyperfunction. The worm test and both human tests go the other way on
direction but not cleanly on programs (worm programs enriched only in
aging; GTEx GO enriched only in development, mTOR in neither; Yazar
neither program enriched anywhere). The bulk mouse test sits in the
middle and splits by tissue. No organism-wide transcriptomic
hyperfunction story survives all five arms. A species-specific or
tissue-specific version is not ruled out by these results, and a
protein-level rather than RNA-level version is not tested here.

## Caveats

1. Arm A and Arm B sex confound. All 30-month mice are male, so the
   aging contrast is sex-confounded at the group level in both mouse
   arms, even though the sex term is kept in the model in every
   primary unit. The confound would have to systematically reverse
   developmental directions to explain the Arm A 0 of 14 result,
   which is speculative, but it is a real limitation.
2. Arm A cross-unit mixing. The primary unique-gene count (3 same
   versus 14 reverse) mixes genes that are shared only across
   different units (6 of the 17 pooled-union genes). The within-unit
   pair count (0 of 14) is the cleanest and is reported as the
   primary within-unit evidence.
3. Arm B tissue split and power. Only 2 tissues qualify, and neither
   per-tissue direction test survives BH. The pooled null hides
   opposite tissue directions; with 2 tissues the split cannot be
   resolved further in this dataset.
4. Worm platform confound and large aging signature. Platform
   (NextSeq versus other) is confounded with age; it is included as a
   covariate, but residual confounding cannot be excluded. The aging
   signature covers 29 percent of the clean universe. Dispersion
   estimates rest on fewer than 3 residual degrees of freedom in
   several fits (3 samples per age group, 2 covariates).
5. GO set retrieval discrepancy. The v1 mouse GO set (135 genes) could
   not be reproduced from QuickGO under any tested scope; mouse tests
   reuse the v1 set while other species use QuickGO sets, so GO set
   sizes are not directly comparable across species.
6. GTEx scope limit. Only the Track 2 primary tissues are derived (5
   tissues, 10 fits). The other 32 eligible tissues are listed in the
   feasibility file and remain a follow-up. The old group is only 32
   donors (9 female, 23 male), and the pooled GTEx result is largely a
   Muscle Skeletal result.
7. Yazar concentration. The direction result rests mostly on T cells,
   above all naive CD4 T cells (19 of the 29 within-unit pairs). The
   developmental contrast (20 to 39 versus 40 to 59) is nearly null in
   most blood cell types: 11 of 19 primary units have no developmental
   genes at all. The aging signature is strongly up-skewed (2,294 up
   versus 354 down).
8. Fly not feasible. AFCA has no young age group; using FCA age 5
   cells would confound dataset with age. No fly result is claimed.
9. Power. Arm A has 17 shared genes (primary) and 14 within-unit
   pairs; a strong same-direction effect is ruled out (13 of 17 same
   would be needed for p below 0.05), but a weak effect is not. Arm B
   has 42 shared genes (28 of 42 needed). Worm has 769 shared genes
   (413 of 769 needed) and is well powered for direction. GTEx has
   1,184 shared genes (627 of 1,184 needed). Yazar has 60 shared genes
   (39 of 60 needed).

## Multiple-testing families (summary)

1. Arm A: Family B1 12 tests, Family B2 8 tests, Family C 6 tests
   named, 4 testable. Significant after BH: pooled-union overlap
   (q 2.66e-17), all 5 per-unit overlaps with at least 1 shared gene
   (q 3.28e-07 to 1.87e-03), primary unique-gene direction
   (q 0.0339), pair direction (q 9.77e-04), majority-vote direction
   (q 0.00391). No per-unit direction test and no program test is
   significant.
2. Arm B: Family B1 3 tests, Family B2 5 tests, Family C 6 tests
   named, 5 testable. Significant after BH: pooled-union overlap
   (p 3.32e-12) and both per-tissue overlaps. No direction test
   significant after BH. No program test significant after BH (GO
   developmental enrichment q 0.0502).
3. Worm: Family B1 10 tests, Family B2 11 tests, Family C 6 tests
   named, 6 testable. Significant after BH: pooled-union overlap
   (q 1.73e-36), 8 per-tissue overlaps, primary unique-gene direction
   (q 2.36e-10), pair direction (q 4.04e-06), majority-vote direction
   (q 0.00850), 5 per-tissue directions (ARSC, Embroynic_cells,
   Germline, Hypodermis, Intestine), mTOR aging enrichment
   (q 1.10e-04), GO aging enrichment (q 4.15e-06).
4. GTEx: Family B1 6 tests, Family B2 6 tests, Family C 6 tests named,
   6 testable. Significant after BH: pooled-union overlap
   (q 5.77e-69), Muscle Skeletal and Whole Blood overlaps, all 3
   pooled direction tests (q 4.94e-15 each), all 3 per-tissue
   direction tests with shared genes (Muscle Skeletal q 4.94e-15,
   Whole Blood q 4.84e-15, Lung q 0.0391), GO developmental enrichment
   (q 2.14e-05), GO direction agreement (q 0.0118). No mTOR test
   significant.
5. Yazar: Family B1 20 tests, Family B2 8 tests, Family C 6 tests
   named, 5 testable. Significant after BH: pooled-union overlap
   (q 5.31e-15), 3 per-unit overlaps (naive CD4 q 2.70e-16, effector
   memory CD4 q 8.02e-05, central memory CD4 q 0.00136), primary
   unique-gene direction (q 7.63e-06), pair direction (q 2.98e-08),
   majority-vote direction (q 5.96e-08), naive CD4 per-unit direction
   (q 7.63e-06). No program test significant.

## Files

1. Report: reports/followup-hyperfunction-v2.md (this file).
2. Feasibility: scripts/check_hyperfunction_v2_feasibility.py,
   results/followup-hyperfunction-v2-feasibility.csv (274 rows).
3. Gene sets: scripts/fetch_hyperfunction_v2_gene_sets.py,
   results/followup-hyperfunction-v2-gene-sets.csv (1,679 rows),
   results/followup-hyperfunction-v2-gene-sets-validation.csv,
   results/followup-hyperfunction-v2-gene-sets-summary.csv.
   Biotype references: data/reference/human-gencode-v26-gene-biotypes.csv,
   data/reference/worm-ensembl-wbcel235-gene-biotypes.csv.
4. Arm A: scripts/run_hyperfunction_v2_arm_a.py,
   results/followup-hyperfunction-v2-arm-a-per-unit.csv,
   results/followup-hyperfunction-v2-arm-a-shared-genes.csv,
   results/followup-hyperfunction-v2-arm-a-dev-pooled-genes.csv,
   results/followup-hyperfunction-v2-arm-a-age-pooled-genes.csv,
   results/followup-hyperfunction-v2-arm-a-unique-gene-votes.csv,
   results/followup-hyperfunction-v2-arm-a-overlap-direction-tests.csv,
   results/followup-hyperfunction-v2-arm-a-program-tests.csv,
   results/followup-hyperfunction-v2-arm-a-program-genes.csv,
   results/followup-hyperfunction-v2-arm-a-summary.csv.
5. Arm B: scripts/run_hyperfunction_v2_arm_b.py,
   scripts/run_hyperfunction_v2_arm_b_test.py,
   results/followup-hyperfunction-v2-arm-b-eligibility.csv,
   results/followup-hyperfunction-v2-arm-b-dev-de_Kidney.csv,
   results/followup-hyperfunction-v2-arm-b-dev-de_Lung.csv,
   results/followup-hyperfunction-v2-arm-b-age-de_Kidney.csv,
   results/followup-hyperfunction-v2-arm-b-age-de_Lung.csv,
   results/followup-hyperfunction-v2-arm-b-dev-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-b-age-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-b-dev-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-b-age-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-b-per-tissue.csv,
   results/followup-hyperfunction-v2-arm-b-shared-genes.csv,
   results/followup-hyperfunction-v2-arm-b-unique-gene-votes.csv,
   results/followup-hyperfunction-v2-arm-b-overlap-direction-tests.csv,
   results/followup-hyperfunction-v2-arm-b-program-tests.csv,
   results/followup-hyperfunction-v2-arm-b-program-genes.csv,
   results/followup-hyperfunction-v2-arm-b-summary.csv, plus
   per-contrast tissue-ranking, bh-check, and orientation-check CSVs.
6. Arm C worm: scripts/run_hyperfunction_v2_arm_c_worm.py,
   scripts/run_hyperfunction_v2_arm_c_test.py,
   results/followup-hyperfunction-v2-arm-c-worm-eligibility.csv,
   results/followup-hyperfunction-v2-arm-c-worm-dev-de_*.csv and
   -age-de_*.csv (9 tissues each),
   results/followup-hyperfunction-v2-arm-c-worm-dev-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-age-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-dev-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-age-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-per-tissue.csv,
   results/followup-hyperfunction-v2-arm-c-worm-shared-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-unique-gene-votes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-overlap-direction-tests.csv,
   results/followup-hyperfunction-v2-arm-c-worm-program-tests.csv,
   results/followup-hyperfunction-v2-arm-c-worm-program-genes.csv,
   results/followup-hyperfunction-v2-arm-c-worm-summary.csv, plus
   per-contrast tissue-ranking and bh-check CSVs.
7. Arm C human GTEx: scripts/run_hyperfunction_v2_arm_c_gtex.py,
   scripts/run_hyperfunction_v2_arm_c_test.py,
   results/followup-hyperfunction-v2-arm-c-gtex-eligibility.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-dev-de_*.csv and
   -age-de_*.csv (5 tissues each),
   results/followup-hyperfunction-v2-arm-c-gtex-dev-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-age-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-dev-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-age-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-per-tissue.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-shared-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-unique-gene-votes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-overlap-direction-tests.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-program-tests.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-program-genes.csv,
   results/followup-hyperfunction-v2-arm-c-gtex-summary.csv, plus
   per-contrast tissue-ranking, bh-check, and orientation-check CSVs.
8. Arm C human Yazar: scripts/run_hyperfunction_v2_arm_c_yazar.py,
   scripts/run_hyperfunction_v2_arm_c_test.py,
   results/followup-hyperfunction-v2-arm-c-yazar-eligibility.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-dev-de_*.csv and
   -age-de_*.csv (25 cell types each),
   results/followup-hyperfunction-v2-arm-c-yazar-dev-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-age-p1-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-dev-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-age-p0-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-per-unit.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-shared-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-unique-gene-votes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-overlap-direction-tests.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-program-tests.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-program-genes.csv,
   results/followup-hyperfunction-v2-arm-c-yazar-summary.csv, plus
   per-contrast cell-type-ranking, bh-check, and orientation-check
   CSVs.
9. Combined summary: results/followup-hyperfunction-v2-summary.csv.
10. Branch: hyperfunction-v2 (from master 2fab807). Do not merge to
   master. No manuscript file was changed.
