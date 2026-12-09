# Run log: propeller step for the cleaned mature-to-old signature (577 rows)

Date written: 2026-12-09. Repo: `~/workspace/agescape-repo`, branch `master`, head `d9c22fb`.
Scope: this log records the exact invocations that produced the committed propeller
outputs for the pooled mature 577-test fraction family. It changes no number in the
paper and touches no tex, PDF, docx, or zip file.

## 1. Commands, in order

Run from the repo root. Steps 1 to 5 build the mammalian propeller file, steps 6
and 7 build the fly and worm propeller file, step 8 assembles the committed
577-row file. Steps 1, 3, 6, and 8 take no arguments. The R commands in steps 2,
4, and 7 take two positional arguments: an input root directory and an output file.

```
python scripts/prepare_mature_propeller.py
Rscript scripts/run_reviewer_phase1_propeller.R data/interim/mature-propeller results/followup-mature-propeller.csv
python scripts/prepare_mature_propeller_hrca.py
Rscript scripts/run_reviewer_phase1_propeller.R data/interim/mature-propeller-hrca results/followup-mature-propeller-hrca.csv
python scripts/append_hrca_propeller_results.py
python scripts/prepare_mature_fly_worm_propeller.py
Rscript scripts/run_reviewer_phase1_propeller.R data/interim/mature-propeller-fly-worm results/followup-mature-fly-worm-propeller.csv
python scripts/build_mature_propeller_full_577.py
```

Step 2, 4, and 7 use the same unchanged R script. Step 7 is quoted verbatim in
`reports/followup-mature-fly-worm-checks.md` line 301. Steps 2 and 4 are
reconstructions, not verbatim quotes: no log in the repo quotes the typed
mammalian or HRCA R command. What fixes them is the scripts, not memory. The
input roots are the `OUTPUT` paths in the prepare scripts
(`scripts/prepare_mature_propeller.py` line 22,
`scripts/prepare_mature_propeller_hrca.py` line 23), and the output files are
the paths the later scripts read (`scripts/append_hrca_propeller_results.py`
lines 28 to 30, `scripts/build_mature_propeller_full_577.py` lines 42 to 45).
See section 6 for what stays unknown.

Optional key-row extraction, run after step 2 and before step 5 in the original
history (commit `eecedca`), then extended by step 5 with 9 HRCA amacrine rows:

```
python scripts/extract_mature_propeller.py
```

## 2. What the R script does

`scripts/run_reviewer_phase1_propeller.R` reads two positional arguments, the
input root and the output file (lines 4 to 6). It reads `manifest.csv` at the
root (line 7), then for each manifest row reads `<key>/counts.csv` and
`<key>/metadata.csv` under the root (lines 11 to 13). It skips a cohort when its
counts table has 0 columns or fewer than 5 rows (lines 15 to 18). It converts
counts to proportions with a 0.5 pseudocount, takes the logit transform
(line 20), and fits a limma model on age plus log total cells, plus sex when it
varies, plus the sequencing platform term when that column is present and varies
(lines 22 to 31). It applies empirical Bayes shrinkage to the age coefficient
(line 31) and writes one row per cell type with effect, standard error, 95
percent interval, p value, within-cohort BH q value, and total degrees of
freedom (lines 36 to 48).

## 3. Input layout (scratch, rebuilt by the prepare scripts)

Each prepare script writes one subdirectory per cohort plus `manifest.csv` at
the root. The subdirectory name is the first 16 hex characters of the SHA-256
hash of `species|organ|cohort`
(`scripts/prepare_mature_propeller.py` line 26,
`scripts/prepare_mature_propeller_hrca.py` line 27,
`scripts/prepare_mature_fly_worm_propeller.py` line 32). Each subdirectory holds
`counts.csv` (rows are donors for mouse and human, pools for fly and worm;
columns are cell types; values are integer cell counts) and `metadata.csv`
(rows are the same donors or pools; columns are `age` and `sex_male`, plus
`platform_nextseq` for worm only). `manifest.csv` holds one row per cohort with
columns `key`, `species`, `organ`, `cohort`, `n_donors`, and `n_cell_types`
(or `n_pools` in the fly and worm script).

Layout relative to the repo root (the scratch roots are not committed, so a
reproducer rebuilds them with steps 1, 3, and 6):

1. `data/interim/mature-propeller/` from `scripts/prepare_mature_propeller.py`.
   Mouse inputs come from `scripts/run_mature_composition_complete.py`
   `mouse_inputs` (16 tissue files `data/interim/m1-qc-cleaned-*.h5ad`, mice 18
   months and older) and `human_inputs` (human donors 30 years and older).
   Blood inputs for cohorts GSE214546 and GSE213516 come from
   `results/followup-mature-pbmc-<cohort>-composition-donor-counts.csv` and
   `results/followup-mature-pbmc-<cohort>-hellinger-donors.csv`
   (`scripts/prepare_mature_propeller.py` lines 49 to 59).
2. `data/interim/mature-propeller-hrca/` from
   `scripts/prepare_mature_propeller_hrca.py`. Nine HRCA retina suites, human
   donors 30 years and older, built from the HRCA aggregate caches through
   `_aggregate` in `scripts/run_followup_organ_10_eye_hrca.py` and the `SUITES`
   definitions in `scripts/run_followup_mature_organ_transports_b_hrca.py`.
   The prepare script asserts every suite minimum age is 30.0 or higher.
3. `data/interim/mature-propeller-fly-worm/` from
   `scripts/prepare_mature_fly_worm_propeller.py`. Three cohorts: fly head (36
   pools, 90 cell types), fly body (36 pools, 72 cell types), worm whole animal
   (9 pools, 16 cell types), from `load_strata` in
   `scripts/run_mature_all_species_fractions.py`. Fly 30 days and older, worm
   6 days and older. Worm metadata also carries `platform_nextseq`; worm sex is
   constant, so the R script drops the sex term for worm.

Cohort counts in the committed mammalian file: 23 distinct cohort values. The
R script skipped 6 mouse tissues for fewer than 5 mature donors (Bladder,
Large_Intestine, Mammary_Gland, Skin, Tongue, Trachea), per
`reports/followup-mature-composition.md` line 191. That leaves 10 mouse tissue
directories, 13 human cohort directories, and 9 HRCA suite directories that
produced rows, 32 directories in total.

## 4. Outputs, with row counts verified against the committed files

Verified 2026-12-09 by reading the committed CSVs at head `d9c22fb`:

1. `results/followup-mature-propeller.csv`: 577 rows (444 human, 133 mouse).
   Of these, 399 rows match keys in the scan file
   `results/mature-all-species-composition.csv` (114 mouse, 285 human); the
   other 178 rows are mammalian rows outside the 577 scan family. The 88 HRCA
   rows in `results/followup-mature-propeller-hrca.csv` are all present in this
   file (0 HRCA rows missing). Step 5 appends the 88 HRCA rows to the 489 rows
   step 2 produced and asserts the HRCA file holds 88 rows in 9 cohorts
   (`scripts/append_hrca_propeller_results.py` lines 47 to 51). Step 5 also
   appends 9 HRCA amacrine rows to
   `results/followup-mature-propeller-key-rows.csv`, which then holds 20 rows,
   and updates `reports/followup-mature-composition.md`.
2. `results/followup-mature-fly-worm-propeller.csv`: 178 rows (162 fly, 16
   worm).
3. `results/followup-mature-propeller-full-577.csv`: 577 rows, one per scan
   row. Assembly and the single BH correction across all 577 propeller p
   values are done by `scripts/build_mature_propeller_full_577.py`, which reads
   the scan file and the two propeller files (lines 42 to 44) and writes the
   output path `OUT` (line 45).
   Verified counts: propeller passes 68 of 577 (mouse 5 of 114, human 14 of
   285, fly 44 of 162, worm 5 of 16); sign agreement against the scan in 478
   of 577; 36 rows enter, 7 drop, 534 unchanged. Independent recomputation of
   the BH values from the committed p value column matches
   `q_propeller_pooled_577` to a maximum absolute difference of 2.2e-16 and
   gives the same pass count, 68. Key rows verified: MSSM L6b neurons q
   0.0144, oligodendrocytes q 0.000282, oligodendrocyte precursor cells q
   4.17e-06, matching tex line 391.
4. `results/followup-mature-propeller-key-rows.csv`: 20 rows (11 rows from
   `scripts/extract_mature_propeller.py` plus 9 HRCA amacrine rows from step 5).

Do not reuse `results/reviewer-phase1-composition-propeller.csv` (612 rows)
for this family. It comes from the full-range young-to-old inputs, and its
p values differ from the mature runs on 398 of the 577 scan rows
(`scripts/build_mature_propeller_full_577.py` docstring lines 20 to 26,
`reports/followup-mature-propeller-full-577.md` lines 40 to 44).

## 5. Software versions

R 4.3.3 with `speckle` 1.2.0 and `limma` 3.58.1, installed on Beast
(`REPRODUCE.md` line 48; `reports/followup-mature-composition.md` lines 174
and 191; commit `eecedca` message). Python steps run in the `agescape` conda
environment, pinned by `environment.lock` (`REPRODUCE.md` lines 44 to 46).
A different R or package version can move the propeller p values
(`REPRODUCE.md` lines 397 to 399).

## 6. What stays unknown or unreproducible, stated plainly

1. The typed mammalian and HRCA R commands (steps 2 and 4) are
   reconstructions by analogy to the verbatim fly and worm command quoted in
   `reports/followup-mature-fly-worm-checks.md` line 301. No log in the repo
   quotes them. The input roots and output files are fixed by the scripts
   cited in section 1, so the reconstruction has one degree of freedom only:
   the absolute path of the repo checkout on Beast, which is not recorded
   anywhere. The layout is recorded relative to the repo root; the absolute
   root path is the reproducer's choice.
2. The scratch input directories (`data/interim/mature-propeller`,
   `data/interim/mature-propeller-hrca`, `data/interim/mature-propeller-fly-worm`)
   are not in the repo. A reproducer must rebuild them with steps 1, 3, and 6
   and cannot check the original `manifest.csv` key values directly. What can
   be checked is the result: the (species, organ, cohort, cell type) keys in
   the committed propeller files match the scan keys exactly where the build
   script requires a match (0 missing, 0 extra, per
   `reports/followup-mature-propeller-full-577.md` verification section).
3. The docstring of `scripts/build_mature_propeller_full_577.py` (line 9)
   describes `results/followup-mature-propeller.csv` as 399 mammalian scan
   rows. The committed file holds 577 rows, of which 399 match the scan. The
   code itself is correct: it indexes all 577 rows by key and matches 399 of
   them to the scan, and the full-577 report states the same 577 row count
   with 399 matched. Only the docstring wording is stale. It does not change
   any output.
4. The R run happened on Beast, not on the Muse VM
   (`REPRODUCE.md` step 7 marks the step BEAST plus R). The propeller R step
   cannot be rerun from the Muse VM as-is; it needs R 4.3.3 with speckle
   1.2.0 and limma 3.58.1.
