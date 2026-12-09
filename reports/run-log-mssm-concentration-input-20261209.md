# Run log: MSSM concentration input h5ad verification, 2026-12-09

Repo: `~/workspace/agescape-repo`, branch master, head `d9c22fb`. One verification pass only. No manuscript file, PDF, docx, zip, or number was changed. No commit or push was made.

## Verdict: FIXED

The MSSM concentration input h5ad was located on Beast at the exact path the producer script reads, with a byte size that matches the manifest entry exactly. The Dec 9 audit gap is closed for the input path. The input does not exist at the script path on this VM, so the step runs on Beast, not here.

## 1. Producer script input

Script: `scripts/run_mature_mssm_concentration.py`

1. Line 26: `REPO_ROOT = Path(__file__).resolve().parents[1]`
2. Line 29: `DATA_ROOT = REPO_ROOT.parent / "agescape-revision-data"`
3. Line 30: `MSSM_H5AD = DATA_ROOT / "mssm.h5ad"`
4. Line 31: `GAO_H5AD = DATA_ROOT / "tmp_organs/organ17_gao_heart/GSE290367_integrated_RNA_adata.h5ad"` (used only by the Gao validation stage, not by the MSSM concentration reads)
5. Line 32: `CACHE_DIR = DATA_ROOT / "mssm_conc_cache"`

The input path is hardcoded. There is no command line argument or config file that sets it. The CLI (lines 975 to 982) takes only a positional `stage` with choices `validate-gao`, `mssm`, `all`, plus `--no-resume`. On Beast the repo lives at `/home/reza/projects/agescape-revision`, so the script input resolves to `/home/reza/projects/agescape-revision-data/mssm.h5ad`.

The script opens the input in three places: line 251 (`mssm_metadata`), line 356 (pass 1 reference building), and line 493 (pass 2 per-donor metrics). Line 310 records `file_size_bytes` from the input file itself into the run probe.

No comment in the script states where the input came from. The provenance is in the manifest and in `data/README.md`, recorded below.

Outputs written by the script:

1. Lines 35 to 38: `results/followup-mature-mssm-concentration-slopes.csv`, `results/followup-mature-mssm-concentration-pooled.csv`, `results/followup-mature-mssm-concentration-qc.csv`, `reports/followup-mature-mssm-concentration.md`
2. Lines 39 to 42: cache files under `mssm_conc_cache`: `gao_validation.json`, `mssm_references.pkl`, `mssm_metrics_checkpoint.pkl`, `mssm_donor_rows.pkl`
3. Lines 968 to 972: the three CSVs and the report are written at the end of `run_mssm`

Gate: `run_mssm` (line 956) raises at line 958 unless `mssm_conc_cache/gao_validation.json` exists with status `PASS`, so the `mssm` stage does not run before the Gao validation stage passes.

## 2. Manifest entry

Manifest: `data/manifest/human_census_2025_11_08_h5ads.json`

1. Line 3: source is `CZ CELLxGENE Census source H5AD files`
2. Line 5: URL template is `https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2025-11-08/h5ads/{dataset_id}.h5ad`
3. Lines 7 to 12, dataset id `37a17b78-4864-4a42-b67b-31c00962795a`:
   - Line 8: `"cohort": "MSSM_DLPFC"`
   - Line 9: `"size_bytes": 36092670231`
   - Line 10: `"etag": "32baf4da380887001565f5d9bda0b406-538"`
   - Line 11: `"sha256": null`
4. The manifest sha256 note states no upstream SHA-256 is published for any Census source h5ad and to verify by `size_bytes`.

No other manifest in `data/manifest/` lists an MSSM or Mount Sinai brain file. A case-insensitive grep for `mssm` across `data/manifest/` matched only this one entry.

## 3. What the reports say

`reports/followup-mature-mssm-concentration.md` (the script output report):

1. Line 7: `Input: /home/reza/projects/agescape-revision-data/mssm.h5ad; 36,092,670,231 bytes; shape 4,140,453 cells x 34,176 genes. All cells are primary DLPFC data, assay ["10x 3' v3"], suspension ['nucleus']. The run used obs['cell_type'], not subclass.`
2. Line 9: `Controls: 1,049,809 cells from 261 donors. Exactly 214 donors have a parseable age, range 19 to 89; 47 lack one. At age 30+, there are 209 donors: 129 male and 80 female. ... The 30-39 reference contains 8 donors.`
3. Line 29: the depth-gated slope rule yields 21 eligible cell types and the residual-df gate leaves 19 fitted scatter/Shannon types. The count 199 appears only inside per-row tables as the donor count for E2 stratum rows (for example lines 144 and 146), not as a total donor count.

`reports/mature-to-old-audit.md`, line 19: lists the MSSM raw Census object as `/home/reza/projects/agescape-revision-data/mssm.h5ad` and the HBCC object as `human-h5ads/5c97eeeb-7e52-44b3-b010-b832b1f5424c.h5ad`, and notes the HBCC UUID object is present.

`data/README.md`, lines 127 to 131 (Traps and warnings, item 1): the `human-h5ads/37a17b78-4864-4a42-b67b-31c00962795a.h5ad` file can be a 0-byte stub; the real 36 GB copy is `mssm.h5ad` at the data root and its byte count matches the manifest exactly (36,092,670,231). A 0-byte MSSM file is a failed download, not the data.

## 4. File existence check

### Beast (Tailscale VM 100, 100.114.14.24, user reza, via `~/workspace/tools/home-ssh.sh beast`)

Checked 2026-12-09 with `ls -l`:

1. `/home/reza/projects/agescape-revision-data/mssm.h5ad`: FOUND. Regular file, 36,092,670,231 bytes, dated Nov 9 18:50. Byte size matches the manifest `size_bytes` exactly (36,092,670,231).
2. `/home/reza/projects/agescape-revision-data/human-h5ads/37a17b78-4864-4a42-b67b-31c00962795a.h5ad`: symlink to `/home/reza/projects/agescape-revision-data/mssm.h5ad`, confirming the manifest dataset id maps to this file.
3. `/home/reza/projects/agescape-revision/scripts/run_mature_mssm_concentration.py`: present, so the script path `DATA_ROOT` resolves as recorded in section 1.
4. `/home/reza/projects/agescape-revision-data/mssm_conc_cache/`: present, containing `gao_validation.json`, `mssm_donor_rows.pkl`, `mssm_references.pkl`, `mssm_run.log`, and `mssm_regenerate.log` (dated Nov 24). The validation gate file exists.

Note from `data/README.md` lines 137 to 140: the Beast disk holding this data root is 100 percent full with 1.7 GB free as of Dec 9, 2026. Nothing was downloaded there.

### This VM

1. `/home/hatch/workspace/agescape-revision-data` does not exist, so the script input path `~/workspace/agescape-revision-data/mssm.h5ad` does not exist on this VM. The step cannot run here as written.
2. A separate copy exists at `/home/hatch/workspace/rev2-mssm-null-scratch/mssm.h5ad`: regular file, 36,092,670,231 bytes, dated Nov 9 16:57. Same byte size as the manifest, but this is NOT the path the producer script reads. Other scripts use it as a scratch alias (see `scripts/data_root.py` lines 39 to 42 and 62, and `scripts/run_rev2_de_interneuron.py` lines 878 to 884). Do not substitute it for the script input without editing the script, which this pass did not do.

## 5. Exact command that runs the MSSM concentration step

Run from the repo root on Beast (`/home/reza/projects/agescape-revision`):

```
python3 scripts/run_mature_mssm_concentration.py all
```

`all` runs the Gao validation stage first, then the MSSM stage. The MSSM-only form is:

```
python3 scripts/run_mature_mssm_concentration.py mssm
```

It works only because `mssm_conc_cache/gao_validation.json` already has status `PASS` on Beast (verified present in section 4); otherwise `run_mssm` raises at script line 958.

## 6. Locations searched

1. Producer script `scripts/run_mature_mssm_concentration.py`, read in full (lines 1 to 982).
2. `data/manifest/human_census_2025_11_08_h5ads.json`, read in full; grep for `mssm` across all of `data/manifest/`.
3. `reports/followup-mature-mssm-concentration.md`, lines 7, 9, and 29; grep for `mssm`, `h5ad`, `209`, and `199` in that report.
4. `data/README.md`, lines 110 to 150 (MSSM stub warning and Beast disk note).
5. `reports/mature-to-old-audit.md`, line 19 (MSSM and HBCC raw Census objects row).
6. Beast: `ls -l` on `/home/reza/projects/agescape-revision-data/mssm.h5ad`, listing of `human-h5ads/`, presence check on the repo script path, listing of `mssm_conc_cache/`.
7. This VM: `ls` on `~/workspace/agescape-revision-data`, `find` for `mssm.h5ad` under `~/workspace` (max depth 4), `ls -l` on `~/workspace/rev2-mssm-null-scratch/mssm.h5ad`.

Nothing in this pass was blocked. The input is verified present on Beast at the script path with the exact manifest byte size.
