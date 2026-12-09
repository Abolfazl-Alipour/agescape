# Run log: mature fly and worm vector numbers, tex lines 470 and 472

Date: 2026-12-09. Repo: `~/workspace/agescape-repo`, branch master, head `d9c22fb`.
Scope: trace every number in `report/plos-one/final-plos-one.tex` lines 470 and 472
to its source. No number in the paper was changed. No tex, PDF, docx, or zip
was touched. `REPRODUCE.md` was not edited.

Status: TRACED, not blocked. Every value below matches a committed CSV at
head `d9c22fb`, and each CSV is written by a committed producer script.
One residual caveat is recorded at the end: the exact historical commands
were reconstructed from the scripts, not copied from a contemporaneous run
log, and the heavy producers were not re-run in this pass.

## 1. The tex lines

Line 470 (fly): 38 depth-adjusted vector-hit cell types; 537 of the 703
pairs of those cell types shared at least one FDR-significant gene; median
Jaccard index 0.0130; fly whole-vector effects not detected in head
(minus 0.142, p 0.60) or body (plus 0.047, p 0.86) at full depth.

Line 472 (worm): day-1 reference gave depth-adjusted effects of plus 1.59
to plus 1.68 standard deviations; balanced day-6 reference gave plus 0.5319
(parametric p 0.0189; permutation p 0.0535).

Line 470 also states that the exploratory-arm analyses "were exploratory and
not mature-restricted". The qualification in section 4 below applies.

## 2. Fly values

### 2.1. 38 vector-hit cell types

Source: `results/extended-afca-vector-tests.csv`, rows with
`model == depth_adjusted` and `q_bh < 0.05`. Recount in this pass:
95 depth-adjusted rows, exactly 38 with `q_bh < 0.05`, each a distinct
cell type. Definition matches `scripts/run_reviewer_phase1_enrichment.py`
lines 73 to 75, which selects hits the same way.

Producer: `scripts/run_afca_aging.py`, function `vector_arm`, which writes
`results/extended-afca-vector-donors.csv` and then calls
`write_vector_results` in `scripts/extended_atlas_utils.py` lines 88 to 131
to write `results/extended-afca-vector-tests.csv` and
`results/extended-afca-vector-global.csv`. Per-unit and global fits use
`fit_unit` and `fit_global` in `scripts/run_cross_species_expression_vector.py`;
`depth_adjusted` adds mean log UMI as a covariate
(`run_cross_species_expression_vector.py` lines 117 to 118 and 161 to 162),
and the global effect is scaled per 40 days of fly age.

Reconstructed command (no age filter exists in this script):

```
python3 scripts/run_afca_aging.py --vector-only
```

Inputs: `data/raw/afca/afca-head.h5ad` and `data/raw/afca/afca-body.h5ad`.
Reference: pooled counts of the same cell type at age 30 days
(`run_afca_aging.py` line 72: `young = part[part.obs["age"] == 30]`).
Scored ages: 30, 50, and 70 days only. Evidence:
`results/extended-afca-vector-donors.csv` contains ages 30.0, 50.0, 70.0
(36 samples), and `results/extended-afca-sample-design.csv` contains ages
30, 50, and 70 only (24 rows each). The composition arm in the same script
applies no age filter, so the design file shows every AFCA age present in
the repo inputs. There is no 5-day fly sample in the inputs used here.

### 2.2. 537 of 703 pairs, median Jaccard 0.0130

Source: `results/reviewer-phase1-fly-hit-overlap-summary.csv`, line 2
(the single data row):

```
n_vector_hit_units,n_pairs,n_units_with_gene_hits,n_pairs_with_overlap,n_pairs_q_below_05,median_jaccard,max_gene_overlap
38,703,37,537,480,0.013029315960912,3122
```

Recount in this pass from `results/reviewer-phase1-fly-hit-gene-overlap.csv`
(703 data rows): 537 rows with overlap above 0, median Jaccard
0.013029315960912 (rounds to 0.0130), 480 rows with `q_bh < 0.05`,
37 units with at least one gene hit. C(38,2) equals 703, consistent.

Chain, two steps:

1. Pair file producer: `scripts/run_reviewer_phase1_enrichment.py`,
   function `fly_overlap` (lines 71 to 99). It reads the 38 hit units from
   `results/extended-afca-vector-tests.csv` (section 2.1), reads per-gene
   FDR-significant gene sets from
   `results/reviewer-phase1-fly-gene-effects.csv`, forms all 703 pairs,
   and writes `results/reviewer-phase1-fly-hit-gene-overlap.csv`.
   Reconstructed command:

   ```
   python3 scripts/run_reviewer_phase1_enrichment.py
   ```

   Note: `main` also fetches Gene Ontology libraries from the network
   (`fetch_go`) and writes the human interneuron enrichment file first;
   the fly overlap step needs the cached files in `data/interim/` to run
   without network access.

2. Summary producer: `scripts/summarize_reviewer_phase1.py`, lines 11 to 23.
   It reads the pair file and writes the summary CSV. Reconstructed
   command:

   ```
   python3 scripts/summarize_reviewer_phase1.py
   ```

   Verification in this pass: this command was re-run, and
   `results/reviewer-phase1-fly-hit-overlap-summary.csv` reproduced
   byte-identically (verified with `diff`). The re-run also rewrote
   `results/reviewer-phase1-go-summary.csv`; that file was restored with
   `git checkout` afterwards, and `git status` shows no remaining diff.

Gene-set source: `results/reviewer-phase1-fly-gene-effects.csv`
(78,585 rows, maximum `q_bh` 0.0499782371473027, so only FDR-significant
rows with `q_bh < 0.05` are stored). Producer:
`scripts/run_reviewer_phase1_gene_concordance.py`, function `fly_strata`
(lines 88 to 99) plus the fly branch of `analyze_stratum` (lines 298 to
307), which keeps genes with Benjamini-Hochberg `q < 0.05` per unit.
Reconstructed command:

```
python3 scripts/run_reviewer_phase1_gene_concordance.py --species "Fruit fly"
```

### 2.3. Head minus 0.142 (p 0.60), body plus 0.047 (p 0.86)

Source: `results/extended-afca-vector-global.csv`, `depth_adjusted` rows,
effect per 40 days, 36 samples each:

- Line 3, body: effect 0.04685793651452298, p 0.8592731195044409.
  Rounds to plus 0.047, p 0.86.
- Line 5, head: effect minus 0.1422455088304785, p 0.6044395600955883.
  Rounds to minus 0.142, p 0.60.

Same producer and command as section 2.1. The tex says "at full depth";
the global file has no downsampled arm, and the depth-adjusted model is
the one cited.

## 3. Worm values

### 3.1. Day-1 reference: plus 1.59 to plus 1.68

The range spans two committed estimators of the same day-1-reference
global effect, both per 14 days:

- Lower end 1.59: `results/extended-worm-vector-global.csv`, line 3,
  `depth_adjusted`, `all_samples`: effect 1.5955845243261044,
  p 4.872939647796171e-05, 12 pools, 12 units.
- Upper end 1.68: `results/extended-worm-vector-global-platform-audit.csv`,
  line 2, `all_annotated_cells`: effect 1.6754876901201718,
  parametric p 4.430120083802341e-05, platform-stratified permutation
  p 0.0024987506246876563.

The platform-audit value is also stated in
`reports/reviewer_response_phase1.md` line 90: "With the day-1 reference,
the platform-adjusted global worm effect was +1.6755 SD over 14 days, with
platform-stratified permutation p = 0.00250." The somatic-only audit row
is 1.6665678669176236; the tex range uses the all-annotated-cells rows.

Producer of the global file: `scripts/run_gao_worm_aging.py`, function
`vector_arm` with `reference_age=1`, which writes
`results/extended-worm-vector-donors.csv` and calls `write_vector_results`
(`scripts/extended_atlas_utils.py` lines 88 to 131). Reconstructed command:

```
python3 scripts/run_gao_worm_aging.py --vector-only --reference-age 1
```

Producer of the audit file: `scripts/audit_gao_worm_vector.py`, which reads
`results/extended-worm-vector-donors.csv`, fits per-unit OLS with age,
mean log UMI, and platform, and fits the global model with unit intercepts,
mean-log-UMI and platform centering, donor-clustered standard errors, and
2,000 platform-stratified age permutations (seed 20261103).
Reconstructed command:

```
python3 scripts/audit_gao_worm_vector.py
```

Inputs: `data/interim/worm-gao-integrated.h5ad`. Reference: pooled counts
of the same cell type at day 1 (`run_gao_worm_aging.py` lines 79 to 104).
Scored ages: 1, 6, 12, and 14 days (12 pools;
`results/extended-worm-vector-donors.csv` and
`results/extended-worm-sample-design.csv`).

### 3.2. Day-6 reference: plus 0.5319 (p 0.0189; permutation p 0.0535)

Source: `results/extended-worm-vector-global-platform-audit-reference6.csv`,
line 2, `all_annotated_cells`: effect 0.5319289961353565,
parametric p 0.01885275031205079, platform-stratified permutation
p 0.05347326336831584. Rounds to plus 0.5319, p 0.0189, permutation
p 0.0535. Also stated in `reports/reviewer_response_phase0.md` line 23
and `reports/reviewer_response_phase1.md` line 90.

Do not confuse this with `results/extended-worm-vector-reference6-global.csv`,
line 3, whose depth-adjusted day-6 effect is 0.3853376169990449
(p 0.1001264281439691). That file is the non-audit global estimator from
`write_vector_results` (no platform term, no donor-clustered errors, no
stratified permutation). The tex value 0.5319 is the platform-audit
estimator only.

Producer chain, two steps:

```
python3 scripts/run_gao_worm_aging.py --vector-only --reference-age 6
python3 scripts/audit_gao_worm_vector.py --suffix -reference6
```

The day-6 reference is balanced across platforms: day 6 included both
sequencing platforms, so platform is not confounded with age in that
reference (tex line 472). Scored ages are again 1, 6, 12, and 14 days
(`results/extended-worm-vector-donors-reference6.csv`).

## 4. Full-range or mature-window: the answer per value

- Fly head and body globals, fly 38 vector hits: scored ages are 30, 50,
  and 70 days. No mature filter was applied by the producer, but the
  AFCA inputs in the repo start at day 30, so these numbers are
  simultaneously full-range for the available fly data and mature-window
  (30-plus) in effect.
- Fly 537 of 703 pairs and median Jaccard 0.0130: the gene sets come from
  `fly_strata` in `scripts/run_reviewer_phase1_gene_concordance.py`,
  which applies an explicit `age >= 30` mask (lines 92 to 93). That mask
  excludes nothing, because the AFCA inputs contain only ages 30, 50,
  and 70. The vector-hit units they are intersected with are the
  full-range hits of section 2.1.
- Worm 1.59, 1.68, and 0.5319: full-range. Scored ages are days 1, 6, 12,
  and 14, including the young day-1 pools. No mature filter exists in
  `scripts/run_gao_worm_aging.py` or `scripts/audit_gao_worm_vector.py`.
  A separate mature worm scope (age 6-plus) exists only in
  `scripts/audit_mature_other_species_pergene.py` line 159
  (`mature_6plus_days`) and in `scripts/run_mature_fly_worm_analogs.py`
  line 73 (`age >= 6`); neither script produced the tex vector numbers.
  A mature fly scope (age 30-plus) exists in
  `scripts/run_mature_fly_worm_analogs.py` line 62 and in the
  `audit_mature_other_species_pergene.py` `mature_30plus_days` scope;
  neither produced the tex vector numbers either.

Consequence for the tex sentence on line 470 ("not mature-restricted"):
it is accurate for the worm numbers and for the fly vector tests, which
carry no age filter. It is imprecise for the fly gene-overlap numbers in
one narrow sense: the gene sets were built behind an explicit age 30-plus
mask. The mask is vacuous on the repo inputs, so the numbers are unchanged
either way, but the sentence does not disclose the mask.

## 5. Methods grounding

- Whole-vector effect: per-cell Hellinger distance to a pooled same-cell-type
  reference, averaged per donor-by-cell-type unit, then fit against age.
  Tex Methods line 205 describes this for mouse and human; the fly and
  worm producers use the same construction with a day-30 fly reference and
  a day-1 or day-6 worm reference.
- Depth-adjusted: the model adds mean log UMI (sequencing depth) as a
  covariate. The worm audit additionally adjusts for platform and uses
  donor-clustered standard errors with platform-stratified permutation
  p values.
- Reference choice: worm day-1 pools are all on one platform, so the
  day-1 reference mixes reference age with platform; the day-6 reference
  is balanced across platforms. That is why the tex reports both.

## 6. Files searched

Tex: `report/plos-one/final-plos-one.tex` lines 470 and 472 (read first),
Methods line 205. Reports: `reports/reviewer_response_phase0.md`,
`reports/reviewer_response_phase1.md` (lines 60 and 90),
`reports/followup-mature-fly-worm-checks.md`, `REPRODUCE.md` (gap 7.3,
lines 407 to 411, which already notes the missing mature-window script
with stale tex line numbers 427 to 429).

Results files read or counted: `results/extended-afca-vector-global.csv`,
`results/extended-afca-vector-tests.csv`,
`results/extended-afca-vector-donors.csv`,
`results/extended-afca-sample-design.csv`,
`results/reviewer-phase1-fly-gene-effects.csv`,
`results/reviewer-phase1-fly-hit-gene-overlap.csv`,
`results/reviewer-phase1-fly-hit-overlap-summary.csv`,
`results/extended-worm-vector-global.csv`,
`results/extended-worm-vector-global-platform-audit.csv`,
`results/extended-worm-vector-global-platform-audit-reference6.csv`,
`results/extended-worm-vector-reference6-global.csv`,
`results/extended-worm-vector-donors.csv`,
`results/extended-worm-vector-donors-reference6.csv`,
`results/extended-worm-sample-design.csv`.

Scripts read: `scripts/run_afca_aging.py`, `scripts/run_gao_worm_aging.py`,
`scripts/audit_gao_worm_vector.py`, `scripts/run_reviewer_phase1_enrichment.py`,
`scripts/run_reviewer_phase1_gene_concordance.py`,
`scripts/summarize_reviewer_phase1.py`,
`scripts/extended_atlas_utils.py` (`write_vector_results`),
`scripts/run_cross_species_expression_vector.py` (`fit_unit`, `fit_global`),
`scripts/audit_mature_other_species_pergene.py`,
`scripts/run_mature_fly_worm_analogs.py`,
`scripts/run_mature_fly_worm_lodo.py`,
`scripts/build_mature_fly_worm_summary.py`,
`scripts/run_rev3_composition_fly_worm_zebrafish.py`.
Grep searches for 0.5319, 1.59, 1.68, 0.142, 0.047, 537, 703, 0.0130,
0.0189, and 0.0535 across `reports/`, `results/`, and `scripts/` were run
and are reflected above.

## 7. Residual caveat (not a block)

No derivation script was written, because no derivation was needed: every
value already sits in a committed CSV written by a committed script.

Two things were not proven in this pass:

1. No contemporaneous run log records the exact historical invocations.
   The commands in sections 2 and 3 are reconstructed from each script's
   argument parser and outputs (flags `--vector-only`, `--reference-age`,
   `--suffix`, `--species`). `REPRODUCE.md` gap 7.3 already records this
   class of gap for these numbers.
2. The heavy producers (`run_afca_aging.py`, `run_gao_worm_aging.py`,
   `audit_gao_worm_vector.py`, `run_reviewer_phase1_gene_concordance.py`,
   `run_reviewer_phase1_enrichment.py`) were not re-run end to end here;
   they need the h5ad inputs and long compute. Only the cheap final step
   was re-executed: `python3 scripts/summarize_reviewer_phase1.py`
   reproduced `results/reviewer-phase1-fly-hit-overlap-summary.csv`
   byte-identically. All other links were verified by reading the
   committed outputs and recounting them from the committed inputs.
