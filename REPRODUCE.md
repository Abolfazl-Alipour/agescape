# Reproduce Paper 1 (Agescape uniformity paper) end to end

This file is the single entry point for reproducing every number and verdict in
the Paper 1 manuscript, `report/plos-one/final-plos-one.tex` (submitted to bioRxiv Dec 8, 2026 as tag biorxiv-v1-2026-12-08; do not edit the tex on master without a new decision). Paper 1 is the uniformity story: the
pooled mature 577-test fraction family, the concentration results, the four-level
hierarchy, the drift results, the interneuron replication, the fly/worm checks,
the 577-wide propeller check, and Figures 1 to 5 plus Supporting Figures S1 to S6.

A fresh person or agent with no context should be able to clone this repo,
download the data, run the scripts in the order below, and reproduce the
committed `results/` tables. Where that is not yet possible, the blocker is
stated explicitly in step 5 and in `data/README.md`. Do not claim a result
reproduces unless you ran the step and compared the output.

## Scope and boundaries

1. Paper 1 only. Paper 2 (mTOR/transport) lives in the separate public repo
   `agescape-mtor` and is out of scope here, except where a Paper 1 script
   still reads a transport file as an input. Do not run the paper-2-only
   scripts listed in `report/plos-one/workflow-manifest.tsv` step 22 notes
   and in `pipeline-map` section 4 (held-out, transport, reverse, organ sweep,
   hyperfunction). They are not Paper 1 results.
2. The manuscript tex is frozen. Nothing in this file builds a PDF, a zip, or
   a docx. The structural checker `scripts/check_plos_manuscript.py` only
   checks that the tex structure is intact; it verifies no number.
3. `scripts/run_all.py` is superseded. Do not run it for Paper 1. The ordered
   run list below (steps 1 to 24) replaces it. `scripts/run_plos_workflow.py`
   is likewise superseded.
4. `report/plos-one/workflow-manifest.tsv` is the machine-readable form of
   the same 24-step list. It has 28 rows for these 24 steps because it splits
   the step 4 composition run into two rows and the steps 23 to 24 figure and
   verification runs into four rows. Same scripts, same order. If the two
   disagree on substance, this file wins and the manifest must be fixed.

## 0. What you need

1. A Linux or macOS machine with at least 250 GB of free disk for the data
   tree plus run caches. The full Beast Agescape data tree is 280 GB; the
   Paper 1 core downloads total about 121 GB (see step 1), the Gao heart
   gunzip adds about 97 GB, and the run caches add more. Do not use a disk
   that is nearly full. The old Beast disk is 100 percent full; never
   download there.
2. `git`, `curl`, and a conda-compatible installer (Miniforge or Miniconda).
   Conda and mamba are not installed on the Muse VM; install one first.
   The environment is defined by `environment.yml` (pinned by
   `environment.lock`). Do not use the system Python: it has no `rdata`,
   no `pytest`, and no `anndata`.
3. R 4.3.3 with `speckle` 1.2.0 and `limma` 3.58.1, for the propeller step
   only (step 7). Every other step is Python.
4. A separate conda environment for the Bayesian stage, from
   `environment-bayesian.yml` (step 21). Do not run the Bayesian scripts in
   the main environment.

Set up the main environment once:

```bash
git clone https://github.com/Abolfazl-Alipour/agescape.git
cd agescape
conda env create -f environment.yml
conda activate agescape
```

The test suite (230 passed, 1 skipped, 3 warnings, exit 0, at the Dec 9, 2026 Beast run on the submit head b3a20d2) runs in this
environment:

```bash
pytest -v
```

## 1. Get the data

Paper 1 needs no new data: every result traces to the committed `results/`
tables plus the core datasets in `data/README.md`. Download them with the
fetch scripts, then point the pipeline at the data root.

```bash
python scripts/fetch_data.py
python scripts/fetch_census_h5ads.py
python scripts/fetch_sea_ad.py
```

`fetch_data.py` reads `data/manifest/*.json` and downloads each file to
`data/raw/`, resuming with `curl -C -` and verifying SHA-256 where upstream
publishes one. Where upstream publishes no checksum (Yazar, Gao heart, the
Census h5ads), it verifies by exact byte size and prints the locally computed
SHA-256 for you to record. Use `--only <filename>` to fetch one file.

Core datasets and sizes (full table in `data/README.md`):

1. Tabula Muris Senis (TMS) droplet atlas, `data/manifest/tms_droplet_raw.json`,
   4,056,529,818 bytes. The per-tissue QC-cleaned h5ad files in
   `data/interim/` (3.7 GB) are regenerable from this file.
2. CELLxGENE Census 2025-11-08, seven h5ad files, 91,247,869,589 bytes total.
   `fetch_census_h5ads.py` reads `data/manifest/human_census_2025_11_08_h5ads.json`.
   The MSSM file is the 36 GB `37a17b78-4864-4a42-b67b-31c00962795a.h5ad`;
   do not trust a 0-byte file of that name in `human-h5ads/` (it is a stub;
   the real copy is `mssm.h5ad` at the data root).
3. SEA-AD middle temporal gyrus, 15 donor h5ad files, about 6.5 GB.
   `fetch_sea_ad.py` reads `data/manifest/sea-ad-mtg-2024-02-13.json`.
4. Gao heart, GEO GSE290367, `GSE290367_integrated_RNA_adata.h5ad.gz`,
   14,913,359,994 bytes. Gunzip it to
   `GSE290367_integrated_RNA_adata.h5ad` (about 97 GB); the pipeline reads
   the gunzipped file.
5. Yazar blood (OneK1K), CELLxGENE `1e44db10-b572-46cc-adae-dcc7acd44ca6.h5ad`,
   4,434,273,970 bytes. GEO GSE196830 holds raw FASTQs only, not the h5ad;
   CELLxGENE is the correct route.
6. AFCA fly atlas (GSE218661), Gao worm (GSE229022), Roux worm atlas, and the
   per-cohort GEO accessions in Appendix B of the manuscript. See
   `data/README.md` for the per-cohort list.

Controlled access (cannot be downloaded by a script):

1. PsychAD donor-level file `data/external/dlpfc-atlas/lifespan_pseudobulk.rds`,
   515 MB, Synapse `syn62064518`, AD Knowledge Portal data use agreement.
   Only the 189-row aggregate is committed. The Paper 1 interneuron and
   concentration numbers that use PsychAD aggregates reproduce from the
   committed files; rebuilding the PsychAD age slopes from scratch needs the
   RDS and cannot be done from the aggregate.
2. Zou skin, Zhou adipose, SenNet liver, and the other blocked cohorts in
   Appendix B are controlled-access or blocked. Their verdicts are "Blocked"
   rows, not analyses; nothing is lost by skipping them.

### Lay out the data

The fetch scripts download into the repo's `data/raw/`. The pipeline reads
some files from `data/raw/` and `data/interim/` (repo-relative) and others
from the data root (`AGESCAPE_DATA_ROOT`, see below). Arrange both:

1. Convert the repo-relative files (AFCA, worm, zebrafish):

   ```bash
   python scripts/prepare_extended_data.py
   ```

   This gunzips the AFCA `.h5ad.gz` files to `data/raw/afca/afca-{head,body}.h5ad`
   (the exact paths the composition script reads) and converts the Gao worm
   RDS to `data/interim/worm-gao-integrated.h5ad` via
   `scripts/extract_seurat_h5ad.py`. It is idempotent: it prints `[OK]` for
   files that already exist.
2. Arrange the data-root files. The pipeline expects this layout under
   `AGESCAPE_DATA_ROOT` (default `/home/reza/projects/agescape-revision-data`):

   ```bash
   export AGESCAPE_DATA_ROOT=/path/to/your/data
   mkdir -p "$AGESCAPE_DATA_ROOT/human-h5ads" \
            "$AGESCAPE_DATA_ROOT/sea-ad/donor-h5ad" \
            "$AGESCAPE_DATA_ROOT/tmp_organs/organ17_gao_heart" \
            "$AGESCAPE_DATA_ROOT/tmp_organs/hcata"
   # Census h5ads (7 files)
   for f in data/raw/*.h5ad; do
     case "$(basename "$f")" in
       37a17b78-4864-4a42-b67b-31c00962795a.h5ad|5c97eeeb-7e52-44b3-b010-b832b1f5424c.h5ad|1b350d0a-4535-4879-beb6-1142f3f94947.h5ad|0bae7ebf-eb54-46a6-be9a-3461cecefa4c.h5ad|dea717d4-7bc0-4e46-950f-fd7e1cc8df7d.h5ad|eb499fd8-7000-419f-8854-926b9b61b11f.h5ad|9f222629-9e39-47d0-b83f-e08d610c7479.h5ad)
         cp "$f" "$AGESCAPE_DATA_ROOT/human-h5ads/" ;;
     esac
   done
   # MSSM is the same Census file under its working name
   cp "$AGESCAPE_DATA_ROOT/human-h5ads/37a17b78-4864-4a42-b67b-31c00962795a.h5ad" \
      "$AGESCAPE_DATA_ROOT/mssm.h5ad"
   # SEA-AD donors (15 files)
   cp data/raw/sea-ad/*.h5ad "$AGESCAPE_DATA_ROOT/sea-ad/donor-h5ad/"
   # Gao heart (gunzip into place; about 97 GB)
   gunzip -c data/raw/GSE290367_integrated_RNA_adata.h5ad.gz \
     > "$AGESCAPE_DATA_ROOT/tmp_organs/organ17_gao_heart/GSE290367_integrated_RNA_adata.h5ad"
   # Yazar blood (copy under its working name)
   cp data/raw/1e44db10-b572-46cc-adae-dcc7acd44ca6.h5ad \
      "$AGESCAPE_DATA_ROOT/tmp_organs/hcata/yazar_1e44db10.h5ad"
   ```

   Use symlinks instead of `cp` if disk is tight; the pipeline only reads
   these files. The Yazar cache the concentration scripts read is derived,
   not downloaded: build it with
   `python scripts/extract_hcata_study_cache.py --study yazar` after the
   copy. The TMS per-tissue files in `data/interim/` are regenerable from
   `data/raw/tms_droplet_raw.h5ad` by `scripts/split_m1_qc_cleaned_per_tissue.py`
   (or by step 2 of the pipeline, `run_m1_pipeline.py`).

Set the data root once, then every script finds it:

```bash
export AGESCAPE_DATA_ROOT=/path/to/your/data
```

The default, when the variable is unset, is the Beast path
`/home/reza/projects/agescape-revision-data`. Every Paper 1 script resolves
its data paths through `scripts/data_root.py`: an explicit `--data-root`
flag (on the four scripts that define it) beats the environment variable,
which beats the Beast default. Do not edit a script to change a path; set
the variable.

## 2. Verify the data you have

```bash
python scripts/verify_data.py
```

This checks the files in `data/raw/` (where the fetch scripts download)
and `data/reference/` against `data/manifest/`. It verifies SHA-256 where
upstream publishes one, and exact byte size where upstream publishes no
checksum (Yazar, Gao heart, the Census h5ads, GTEx gene reads). It does not
download anything. The core files must PASS: `tms_droplet_raw.h5ad`,
the seven Census h5ads, the 15 SEA-AD donor files, the Gao heart `.gz`,
the Yazar h5ad, the AFCA head/body files, the Gao worm file, and the NMR
skin file. FAILs for follow-up or optional cohorts you have not downloaded
are expected; they do not block the core pipeline. Files a manifest marks
as not downloaded are reported SKIP, not FAIL. If a core file is missing,
go back to step 1.

## 3. Run the pipeline in order

Run the steps in this order; each step's inputs are the previous steps'
outputs or the downloaded data. `BEAST` marks a step that needs the
downloaded core data (Census h5ads, Gao/Yazar matrices, or Beast caches)
and cannot run from the committed files alone. `CLONE` marks a step that
runs from the committed repo files only. The same list, in machine-readable
form, is `report/plos-one/workflow-manifest.tsv`.

1. Verify data: `python scripts/verify_data.py`. (CLONE + data)
2. Mouse QC and differential expression (upstream, full-range):
   `python scripts/run_m1_pipeline.py`, then `python scripts/run_m2_pipeline.py`.
   M1/M2 outputs feed everything; they need the TMS atlas. (BEAST)
3. P1m derivation: `python scripts/run_mature_p1m_derivation.py`.
   Writes the 1,914-gene file, 36 per-unit DE files, P0m, and overlap tables.
   Needs M1/M2 plus the TMS h5ad. (BEAST)
4. Core composition, full-range then mature:
   `python scripts/run_organ_composition.py` ->
   `python scripts/run_mature_only_composition.py` (399 refit) ->
   `python scripts/run_mature_composition_complete.py` (secondary checks) ->
   `python scripts/run_mature_lung_study_sensitivity.py` (lung study-aware;
   reads the complete tables). Needs Census slices. (BEAST)
5. Fly/worm/zebrafish 624 family:
   `python scripts/run_rev3_composition_fly_worm_zebrafish.py` ->
   `python scripts/recompute_605_family.py` (605 comparator; pure recompute
   from the committed 624 file). (BEAST for the 624; CLONE for the 605)
6. All-species 577 assembly:
   `python scripts/run_mature_all_species_fractions.py`. Reads the complete
   mammalian tables plus the fly/worm tables; writes the 577 file and the
   reconciliation. (CLONE, given steps 4 and 5)
7. Propeller: `python scripts/prepare_mature_propeller.py`
   (plus `prepare_mature_propeller_hrca.py` for HRCA) ->
   `Rscript scripts/run_reviewer_phase1_propeller.R`
   (R 4.3.3, speckle 1.2.0, limma 3.58.1) ->
   `python scripts/build_mature_propeller_full_577.py` (one BH over 577).
   (BEAST + R). The exact R invocation and scratch layout are recorded in
   `reports/run-log-propeller-20261209.md` (Dec 9, 2026).
8. Fly/worm checks: `python scripts/run_mature_fly_worm_lodo.py` ->
   `python scripts/run_mature_fly_worm_analogs.py` ->
   `python scripts/build_mature_fly_worm_summary.py`. (BEAST)
9. Subtissue macrophage: `python scripts/run_subtissue_macrophage.py`.
   Runnable from local `data/interim/`. (CLONE)
10. Full-depth concentration:
    `python scripts/run_followup_mature_fulldepth.py` (Gao + Yazar) then
    `python scripts/run_mature_mssm_concentration.py` (MSSM brain).
    (BEAST)
11. Between-subject and Nov 17 depth/spread/survivor:
    `python scripts/run_mature_between_subject.py`
    (or `run_mature_between_subject_yazar_a2_parallel.py` for the slow Yazar
    arm) + `python scripts/run_mature_nov17_depth.py` +
    `python scripts/run_mature_nov17_donor_spread.py`. (BEAST)
12. Block 1 naive CD4 dispersion:
    `python scripts/run_mature_block1_residual_dispersion.py` ->
    `python scripts/recompute_mature_block1_ncd4_debiased.py`
    (independent debiased recompute). The recompute reads Beast cache
    tables, not rerunnable from the clone alone. (BEAST)
13. Block 6 depth: `python scripts/run_followup_mature_block6_depth_extension.py`.
    Reads the Nov 17 depth file from step 11. (BEAST)
14. Drift: `python scripts/run_cross_species_expression_vector.py` ->
    `python scripts/run_rev2_hellinger.py` ->
    `python scripts/run_mature_drift_restricted.py`
    (reads the rev2 and rev3-bayesian frequentist tables). (BEAST)
15. Mouse lung disorder and IPF entropy:
    `python scripts/run_mature_h3_disorder.py` +
    `python scripts/run_followup_de_man_entropy.py`. (BEAST)
16. Blocks 2/3/7/8 (coordination, profile cloud, survivor, categorical):
    `python scripts/run_mature_block2_gcl.py`,
    `python scripts/run_mature_block3_profile_cloud.py`,
    `python scripts/run_followup_mature_block7_survivor_within_type.py`,
    `python scripts/run_mature_block8_categorical_signature.py`; then
    `python scripts/run_mature_nov17_survivor.py` (reads the drift donor
    tables from step 14). (BEAST)
17. Concordance and hierarchy:
    `python scripts/run_rev2_concordance.py --mature_only` (mouse) +
    `python scripts/run_rev2_joint_concordance.py --mature_only --species Human|Fruit fly|C. elegans|Zebrafish` ->
    `python scripts/run_mature_concordance_hierarchy.py`
    (Level 0 + Level 2; reads the concordance files). (BEAST). The exact
    `--mature_only` invocations are recorded in
    `reports/run-log-concordance-20261209.md` (Dec 9, 2026).
18. Level 3 (summary stays in Paper 1; full detail is Paper 2):
    `python scripts/run_mature_matched_p1m.py` ->
    `python scripts/run_mature_matched_p1m_pathways.py`
    (builds its GO mapping in R from `org.Mm.eg.db` 3.18.0 and `GO.db`
    3.18.0; it takes no external GO files).
    (BEAST)
19. Interneuron: `python scripts/run_rev2_de_interneuron.py` (full-range
    Rev2 tables) -> `python scripts/run_followup_mature_interneuron_replication.py`
    (30-plus refit) -> `python scripts/run_mature_interneuron_go.py`
    (GO; external files fetched by `python scripts/fetch_go_files.py`,
    see `reports/run-log-go-files-20261209.md`) ->
    `python scripts/run_followup_sea_ad_interneurons.py` (SEA-AD check).
    (BEAST)
20. Published benchmark:
    `python scripts/run_mature_block10_published_benchmark.py` (30-plus
    rerun of Block 10). (BEAST)
21. Bayesian: `python scripts/run_rev3_bayesian_vector_mature_only.py`
    (mouse drift hierarchical; `environment-bayesian.yml`) ->
    `python scripts/run_mature_bayesian.py` (conjugate refits over the
    committed frequentist tables). Do NOT run
    `scripts/run_mature_bayesian_human_drift.py` expecting a Paper 1 number:
    it did not converge, and the tex reports no mature human Bayesian drift
    numbers. (BEAST + separate env)
22. Follow-up cohorts (Appendix B; each independent, any order after steps
    3 and 4): the `run_followup_organ_01` to `run_followup_organ_17`
    scripts, `run_followup_pbmc.py` + `run_mature_pbmc.py`,
    `run_followup_ts2_remaining.py`, `run_followup_gtex_v8.py`,
    `run_followup_lake_kidney.py`, `run_followup_muscle.py`,
    `run_followup_ovary*.py`, `run_followup_cui_testis.py`,
    `run_followup_nmr_spleen_t_gse214390.py`. (BEAST / GEO downloads;
    several are blocked-cohort audits, not analyses.)
23. Figures (runnable from this clone, committed results only):
    `bash scripts/build_all_figures.sh` (Figures 1 to 5) then
    `python3 scripts/build_si_figures.py` (Supporting Figures S1 to S6).
    (CLONE)
24. Verification: `python3 scripts/verify_paper1_numbers.py` (headline
    numbers, 19 checks; see step 4) then
    `python scripts/check_plos_manuscript.py` (structural check of the tex).
    (CLONE)

Do not run the dead or superseded builders: `scripts/build_mature_figures.py`,
`scripts/build_rev2_manuscript_figures.py`, `scripts/build_nature_figures.py`,
`scripts/build_optimization_figures.py`, and
`scripts/build_reviewer_phase3_figures.py` produce the old `figures-v2/`
numbering and are superseded by the `figures-v3/` builders in step 23.

## 4. Verify the outputs match the committed results

1. Headline numbers (fast, no data needed; reads only the committed
   `results/` files):

   ```bash
   python3 scripts/verify_paper1_numbers.py
   ```

   Expect 19/19 PASS and exit code 0. It checks: 577 rows and 39 passes
   with q < 0.05; per-species 114/285/162/16 tests and 2/11/25/1 passes;
   the three MSSM headline rows (L6b +0.019765/yr, q 0.004211;
   oligodendrocyte +0.017269, q 0.004505; OPC -0.011896, q 0.004237);
   P1m 1,914 rows; Level 0 311 rows; propeller 577 rows, 68 passes, 478
   sign agreements; pathway 0 agree / 0 disagree / 1,423 unclear of 1,423;
   matched-gene sign agreement 0.391 floored / 0.388 unfloored; direction
   count 280/1,423 = 19.7 percent vs 38.6 percent expected. A failing check
   prints the expected and actual values; exit code is 1.
2. Figures: after step 23, compare the rebuilt `figures-v3/` and
   `figures-si/` files against the committed ones. The figure builders read
   only committed files, so a fresh clone should rebuild them identically
   up to floating-point round-off (see step 5).
3. Full comparison: after a full run, `git status` should show no changes
   to the committed `results/` files beyond floating-point round-off. If a
   script rewrites a committed file with a different value, that is a real
   discrepancy: record the file, the row, the expected value, and the
   actual value, and do not overwrite the committed file silently.

## 5. What reproduces exactly, what does not, and why

"Exactly to the bit" is the goal. Where byte-identical output is impossible,
this section states where and why. Do not claim bit-identical reproduction
you did not verify by comparing outputs.

1. Verified to reproduce exactly or within float round-off (1e-16 level,
   not bit-identical): the LODO muscle recompute
   (`scripts/run_mature_lodo_muscle.py`, new in this fix) matches the
   committed `results/followup-mature-lodo-muscle.csv` to a maximum
   difference of 1.94e-16 across all 12 rows, with full-slope differences
   of 8.3e-17 and 6.9e-17. That is floating-point round-off from summation
   order, not a different result. Treat any recomputed table that agrees
   to 1e-12 relative as matching; anything larger is a discrepancy.
2. Verified by value equality: the Level 3 numbers in
   `scripts/build_fig3_hierarchy.py` now read from the committed CSVs
   instead of hardcoded constants, and the values match the old constants
   exactly (floored 0.391156 vs 0.391, unfloored 0.387960 vs 0.388,
   pathway 0/0/1,423 of 1,423, direction 280/1,423 = 19.68 percent vs
   38.58 percent expected). The old constants are kept as assertions in
   the script.
3. Verified by the 19/19 headline check (step 4, item 1) on the committed
   files. That check reads the committed tables; it does not re-run the
   pipeline.
4. Not verified by a full end-to-end run in a fresh clone: most mature
   steps need the downloaded core data and the Beast caches, and the
   fresh-clone clean-room attempt was blocked at step 1 by a runtime
   security notice on the cloned directory (see item 8). The environment
   creation, the fetch scripts, the 24-step run, and the figure rebuild
   were not run end to end in a clean directory. What was verified instead:
   the committed-CSV checks above, the LODO recompute, the Fig 3
   value-equality check, and `py_compile` on every edited script.
5. Determinism: fixed seeds are recorded in `workflow-manifest.tsv` where
   a step uses one (for example the 200-draw nulls use seed 20261105, the
   pathway noise floor uses seed 20261126, the drift Hellinger uses seed
   42). Where a script has no fixed seed, its output is not guaranteed
   bit-identical across runs; record the seed gap if you find one.
6. Version drift: the propeller step pins R 4.3.3, speckle 1.2.0, and
   limma 3.58.1. The Python environment pins are in `environment.lock`.
   A different R or package version can move the propeller p-values; if
   you run with a different version, record it.
7. Known gaps, closed Dec 9, 2026 (see the run logs for the residual
   caveats):
   1. Concordance `--mature_only` invocation: CLOSED. Exact commands are
      in `reports/run-log-concordance-20261209.md`. Residuals: the
      `followup-mature-concordance-six-species.csv` file has no identified
      producer script (its values check out); the hierarchy `assemble`
      step needs the uncommitted `scratch/hierarchy/` directory; whether
      `--mouse-only` was passed is unknowable because both forms write
      identical files.
   2. Propeller R invocation and scratch layout: CLOSED. Exact commands
      and the scratch layout are in
      `reports/run-log-propeller-20261209.md`. Residuals: the mammalian
      and HRCA R commands are reconstructions by analogy to the fly/worm
      command quoted in `reports/followup-mature-fly-worm-checks.md`;
      the scratch input directories are not in the repo and must be
      rebuilt by the prepare scripts.
   3. Mature fly/worm vector numbers (tex lines 470 and 472): TRACED.
      Every value matches a committed CSV, each written by a committed
      producer script; see `reports/run-log-fly-worm-vectors-20261209.md`.
      The worm numbers are genuinely full-range (no mature filter exists
      in the worm vector producers); the fly numbers score ages 30, 50,
      and 70 days only, so they are mature-window in effect. The heavy
      producers were not re-run in this pass.
   4. MSSM concentration input h5ad: CLOSED. The input is
      `/home/reza/projects/agescape-revision-data/mssm.h5ad` on Beast,
      36,092,670,231 bytes, matching the Census manifest entry exactly;
      see `reports/run-log-mssm-concentration-input-20261209.md`. The
      step runs on Beast, not from this clone: the input does not exist
      at the script path on the Muse VM.
   5. The mature human Bayesian drift file exists but must not be used:
      the run did not converge and the tex reports no mature human Bayesian
      drift numbers.
   6. GO files: CLOSED, with a correction. The four files under
      `/tmp/go_data/` feed `scripts/run_mature_interneuron_go.py`, NOT
      the Level 3 pathway step (the pathway script builds its GO mapping
      in R from `org.Mm.eg.db` 3.18.0 and `GO.db` 3.18.0). The fetch
      script `scripts/fetch_go_files.py` downloads the pinned versions
      and verifies checksums; see `reports/run-log-go-files-20261209.md`.
      Residual: the exact Nov 24, 2026 `gene2go.gz` cannot be re-fetched
      (NCBI serves latest only), but the human extract reproduces
      exactly from the current download.
8. Clean-room blocker: a fresh clone to `~/workspace/paper1-cleanroom/agescape`
   stalled during the clone and the runtime raised a security notice
   forbidding any operation inside that directory (no git, no package
   manager, no editor, no running its content). The partial clone (89 MB
   `.git`, no working tree) was left alone. Do not re-clone or resume
   without explicit user confirmation in plain words. The full fresh-clone
   end-to-end verification was therefore not completed; this file documents
   what was verified by other means instead.

## 6. Hard blockers that remain

1. PsychAD donor-level RDS (`syn62064518`, 515 MB) needs an AD Knowledge
   Portal data use agreement. Without it, the PsychAD age slopes cannot be
   rebuilt from scratch; only the committed aggregates reproduce.
2. The core downloads total about 121 GB and need about 250 GB free with
   caches. The Census h5ads (91 GB), Gao heart (15 GB download, 97 GB
   gunzipped), Yazar (4.4 GB), SEA-AD (6.1 GB), and TMS (4.1 GB) are all
   public, but they are large and slow.
3. R 4.3.3 with speckle 1.2.0 and limma 3.58.1 is required for the propeller
   step. No R runner exists in the repo; install R separately.
4. Conda or mamba must be installed first; neither is on the Muse VM.
5. The Beast old disk is 100 percent full (1.7 GB free as of Dec 9, 2026). Never download
   data there. The 1 TB disk at `/home/reza/zfs-1tb` holds Connectome data
   only, no Agescape data.
6. The GO files for the interneuron GO step live under `/tmp/go_data/`
   on Beast and are not in the repo; `scripts/run_mature_interneuron_go.py`
   takes them as arguments (`--obo`, `--gene2go-human`, `--symbol-map`,
   `--alias-map`). Fetch them with `python scripts/fetch_go_files.py
   --out-dir <dir>`; see `reports/run-log-go-files-20261209.md` for the
   pinned versions and checksums. Correction Dec 9: these files do NOT
   feed the Level 3 pathway step; that script builds its GO mapping in R
   from `org.Mm.eg.db` 3.18.0 and `GO.db` 3.18.0.
7. The HBCC mature interneuron input is the public CELLxGENE Census HBCC
   h5ad (`data/manifest/human_census_2025_11_08_h5ads.json`, 14,150,652,636
   bytes). The mature refit was completed by
   `scripts/run_followup_mature_interneuron_replication.py` (Item 7); see
   `reports/followup-mature-hbcc-provenance.md`. An earlier block-9 run
   reported the HBCC arm UNTESTABLE only because that block looked for a
   scratch copy at `scratch/hbcc.h5ad` that was never filled; that verdict
   was corrected Nov 24 and does not mean HBCC data is absent. The mature
   interneuron replication uses MSSM plus HBCC.
