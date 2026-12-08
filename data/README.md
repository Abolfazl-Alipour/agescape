# Data for Paper 1 (Agescape uniformity paper)

This file lists every dataset Paper 1 needs, where it comes from, how big it
is, whether it is public or controlled, and which results cannot be reproduced
without it. The run order and verification steps are in `../REPRODUCE.md`.
The machine-readable manifests for most files are in `data/manifest/`.

## Layout of this repo's `data/`

1. `data/manifest/` — committed. 41 JSON files (now 43, with the Yazar and
   Gao heart manifests added). Each records the source, accession, size, and
   checksum where upstream publishes one. Only 15 of the original 41 were
   directly fetchable by `scripts/fetch_data.py`; the rest are descriptive
   records. The new Yazar and Gao heart manifests are fetchable.
2. `data/reference/` — committed. 11 files plus `MANIFEST.json`, about
   5.4 MB. Ensembl 106 reference tables (orthologs, gene chromosomes) and
   SenMayo / Zhang 2021 gene sets, all SHA-256 pinned. No download needed.
3. `data/raw/` — gitignored, local only. Source matrices as downloaded
   (TMS droplet raw h5ad, NMR skin gz). About 3.9 GB on the Muse VM.
4. `data/interim/` — gitignored, local only. 17 QC-cleaned per-tissue TMS
   h5ad files, about 3.7 GB. Regenerable from `data/raw/tms_droplet_raw.h5ad`
   by `scripts/run_m1_pipeline.py` and `scripts/split_m1_qc_cleaned_per_tissue.py`.
5. `data/external/` — gitignored, never committed. Controlled-access data
   (PsychAD donor-level RDS). See the controlled-access section below.

Nothing in `data/raw/`, `data/interim/`, or `data/external/` is in git. A
fresh clone has only `data/manifest/` and `data/reference/`; everything else
must be downloaded (public) or obtained under agreement (controlled).

## Core datasets (Paper 1 main results)

| Dataset | Source / accession | Size | Access | How to obtain | Paper 1 results that need it |
|---|---|---|---|---|---|
| Tabula Muris Senis (TMS) droplet, mouse | Figshare `https://ndownloader.figshare.com/files/23938934` | 4,056,529,818 B | Public | `python scripts/fetch_data.py` (SHA-256 in `data/manifest/tms_droplet_raw.json`) | Mouse fractions (114 tests, 2 pass), cleaned mature-to-old signature derivation (1,914 genes), drift, hierarchy, concentration, Bayesian refits. The single most important Paper 1 dataset. |
| CELLxGENE Census 2025-11-08, 7 human h5ads | S3 template `https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2025-11-08/h5ads/{dataset_id}.h5ad` | 91,247,869,589 B total: MSSM 36,092,670,231; HBCC 14,150,652,636; BAL 12,689,374,372; Lung Integrated 21,860,270,887; Lung CellRef 4,157,945,050; Kidney SCR v15 1,821,612,787; Kidney LivingDonor 475,343,626 | Public (open Census release, no login) | `python scripts/fetch_census_h5ads.py` (verifies by exact byte size; S3 ETags recorded in `data/manifest/human_census_2025_11_08_h5ads.json`; no upstream SHA-256 exists) | Human fractions (285 tests, 11 pass, incl. MSSM L6b, oligodendrocyte, OPC headlines), human concentration, between-subject tests, interneuron replication (MSSM + HBCC, Fig. 5), lung/kidney/BAL fraction arms. |
| SEA-AD middle temporal gyrus, 15 donor h5ads | Allen Brain Map; S3 `https://sea-ad-single-cell-profiling.s3.us-west-2.amazonaws.com/MTG/RNAseq/previous_objects/donor_objects/<donor>_SEAAD_MTG_RNAseq_final-nuclei.2024-02-13.h5ad`; doi 10.1038/s41593-024-01774-5 | About 6.1 GB total | Public (open S3 bucket, no login) | `python scripts/fetch_sea_ad.py` (per-donor SHA-256 in `data/manifest/sea-ad-mtg-2024-02-13.json`) | Interneuron replication third cohort (SEA-AD fails, Fig. 5); SEA-AD human fraction rows; donor-level depth tests. |
| Gao human heart snRNA atlas | GEO GSE290367; Gao et al., Genome Biology 2026;27:126; doi 10.1186/s13059-026-04061-7; PMID 41937210 | `GSE290367_integrated_RNA_adata.h5ad.gz` 14,913,359,994 B; gunzipped about 97 GB | Public (GEO) | `python scripts/fetch_data.py` (manifest `data/manifest/GSE290367_gao_heart.json`; verifies by exact byte size; GEO publishes no checksum). Gunzip to `GSE290367_integrated_RNA_adata.h5ad` before running. | Concentration (scatter, entropy, mature-silent ectopic count fall in Gao heart), between-subject tests, naive CD4/CD8 dispersion, Fig. 2. Content check after gunzip: 2,275,105 nuclei, 13 cell types, 299 donors. |
| Yazar human blood (OneK1K) | CELLxGENE collection `dde06e0f-ab3b-46be-96a2-a8082383c4a1`, dataset `3faad104-2ab8-4434-816d-474d8d2641db`, version file `1e44db10-b572-46cc-adae-dcc7acd44ca6.h5ad`; Yazar et al., Science 2022;376(6589):eabf3041; doi 10.1126/science.abf3041; PMID 35389779 | 4,434,273,970 B; 1,248,980 cells | Public (CELLxGENE) | `python scripts/fetch_data.py` (manifest `data/manifest/yazar_onek1k_blood.json`; verifies by exact byte size; CELLxGENE publishes no SHA-256). GEO GSE196830 holds raw FASTQs only, not the h5ad; CELLxGENE is the correct route. | Concentration (scatter, entropy, mature-silent ectopic count fall in Yazar blood), between-subject tests, naive CD4 dispersion (the one surviving drift candidate), Fig. 2. Fingerprint: 1,248,980 cells minus 131 doublet cells = 1,248,849 kept cells, exactly the repo's number. |
| Fly AFCA (Aging Fly Cell Atlas), head + body | GEO GSE218661; FTP `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE218nnn/GSE218661/suppl/GSE218661_adata_head_S_v1.0.h5ad.gz` and `..._body_S_v1.0.h5ad.gz` | Head 560,392,809 B; body 424,596,362 B | Public | `python scripts/fetch_data.py --include-optional` (SHA-256 in `data/manifest/afca_head.json` and `afca_body.json`) | Fly fractions (162 tests, 25 pass; 20 headline fly rows), fly concentration/hierarchy, fly-vs-worm comparison. |
| Worm Gao integrated atlas | GEO GSE229022; `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229022/suppl/GSE229022_integrated_seurat_revision.rds.gz` | 8,215,744,742 B | Public | `python scripts/fetch_data.py --include-optional` (SHA-256 in `data/manifest/worm_gao_integrated.json`); needs `scripts/extract_seurat_h5ad.py` to convert RDS to h5ad | Worm fractions (16 tests, 1 pass; ARSC cluster headline), worm concentration/hierarchy. |
| Worm Roux atlas | `https://storage.googleapis.com/worm_public/ad_worm_aging.h5ad` | 4,127,662,802 B | Public | `python scripts/fetch_data.py --include-optional` (SHA-256 in `data/manifest/worm_roux_atlas.json`) | Second worm atlas for worm replication / sensitivity. |
| Naked mole-rat skin | GEO GSE152886; `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152886/suppl/GSE152886_raw_data.csv.gz` | 28,659,764 B | Public | `python scripts/fetch_data.py` (SHA-256 verified; file already in `data/raw/` on the Muse VM) | Cross-species (NMR) arm; not a Paper 1 headline result. |

## Follow-up cohorts (Appendix B record)

These feed the Appendix B cohort record and the exploratory arms, not the
Paper 1 headline numbers. Each has a per-cohort script under `scripts/`
(`run_followup_organ_01` to `run_followup_organ_17`, `run_followup_pbmc.py`,
`run_followup_ts2_remaining.py`, `run_followup_gtex_v8.py`,
`run_followup_lake_kidney.py`, `run_followup_muscle.py`,
`run_followup_ovary*.py`, `run_followup_cui_testis.py`,
`run_followup_nmr_spleen_t_gse214390.py`) and a manifest or analysis plan
in `data/manifest/`.

| Cohort | Accession | Size | Access |
|---|---|---|---|
| Skin, Sole-Boldo | GEO GSE130973 | See manifest | Public |
| Skin fibroblasts, bulk | GEO GSE307377 | See manifest | Public |
| Pancreas, Enge | GEO GSE81547 | See manifest | Public |
| Bone marrow, Adelman | GEO GSE104406 | See manifest | Public |
| Bone marrow HSC | GEO GSE302126 | See manifest | Public |
| Retina, Yan | GEO GSE148077 (within HRCA) | See manifest | Public |
| Retinal pigment epithelium, bulk | GEO GSE159435 | See manifest | Public |
| Retina, HRA014708 | Figshare matrices | See manifest | Public |
| HRCA (Human Retina Cell Atlas) | CELLxGENE collection 4c6eaf5c | See manifest | Public |
| PBMC, Zhu + Thomson | GEO GSE213516, GSE214546 | 876,910,719 B; 2,238,830,714 B | Public |
| Tabula Sapiens 2.0 blood | CELLxGENE `e5f58829-1a66-40b5-a624-9046778e74f5` | 2,568,875,081 B | Public |
| GTEx v8 bulk RNA-seq | GTEx Portal / GCS `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz` | 917,091,994 B | Public (expression file only; donor-level genotypes are dbGaP controlled and are NOT used) |
| Lake kidney atlas | GEO GSE183279 (scCv3 GSE183276, snCv3 GSE183277) | Expression 3.5 GB | Public |
| de Man lung | GEO GSE281219 + GSE136831 | RAW tar 1,589,473,280 B; counts 2,150,633,813 B | Public |
| Perez muscle snRNA | GEO GSE167186, per-donor files | 17 donors | Public |
| Kedlian muscle atlas | ArrayExpress E-MTAB-13874 | Metadata only on Beast | Public (metadata); expression acquisition not documented |
| Ovary, Jin + Byrne | GEO GSE202601, GSE329417 | Jin 158 MB; Byrne 26 GB | Public |
| Testis, Cui | GEO GSE254315, 75 files | 1,023,527,328 B total | Public |
| NMR spleen T cells | GEO GSE214390 | See manifest | Public |
| Zebrafish testis | GEO GSE275361 | RAW 527,769,600 B | Public (GEO); the 9.3 GB Google Drive RDS is unverified for direct download |

Blocked cohorts (verdict "Blocked" in Appendix B, not analyses): Zou skin,
Zhou adipose, SenNet liver, 3-donor gut, bracket-only liver/heart, muscle
download stalled, testis no crosswalk. Their scripts are audits or blockers,
not producers.

## Controlled access: PsychAD (the only controlled-access dataset in Paper 1)

1. File: `data/external/dlpfc-atlas/lifespan_pseudobulk.rds`, 539,406,079 B
   (515 MB), MD5 `aef628e7bc2e5134b790d98c6f57ec48`.
2. Source: Synapse `syn62064518/lifespan_pseudobulk.rds`, AD Knowledge Portal
   data use agreement. No public URL exists. A fresh person must apply for
   AD Knowledge Portal / Synapse access under the DUA with an authorized
   Synapse account, then download `syn62064518/lifespan_pseudobulk.rds`
   and verify the MD5. Do not promise a timeline for approval; it was not
   verified.
3. Location: Beast only, inside the Beast repo checkout
   `/home/reza/projects/agescape-revision/data/external/dlpfc-atlas/`.
   It is NOT in this repo, NOT on the Muse VM, and is gitignored
   (`data/external/` in `.gitignore`). Never commit it, its credentials,
   donor-level scores, or donor identifiers.
4. What needs it to recompute from scratch: the PsychAD per-cell-type
   cleaned-signature transport slopes and the 2,000-draw matched null
   (`scripts/run_mature_p1m_transport.py`, `scripts/run_m10_pipeline.py`,
   `scripts/run_mature_psychad_m10.py`); the PsychAD EN_L3_5_IT_3 surviving
   row in the primary human fraction family; PsychAD whole-cortex slopes.
   201 mature donors (age 30 to 97), 27 cell types.
5. What reproduces WITHOUT it: the committed aggregates already in the repo
   (`results/followup-mature-p1m-transport.csv`,
   `results/followup-mature-psychad-m10-regressions.csv`,
   `results/followup-mature-psychad-m10-null200.csv`,
   `results/followup-mature-psychad-m10-confounder-audit.csv`,
   `results/followup-mature-psychad-m10-cohort-summary.csv`,
   `results/followup-mature-psychad-m10-runtime.csv`,
   `reports/followup-mature-psychad.md`). A fresh person can verify the
   Paper 1 PsychAD numbers from these committed files but cannot re-derive
   them or re-run the nulls without the RDS.
6. Exact M9/M10 donor overlap is unresolved, so PsychAD is not independent
   replication of the Census (MSSM/HBCC) results. A fresh person re-deriving
   this needs the RDS plus the MSSM/HBCC Census files.
7. The 189-row mTOR aggregate and its donor-level source exist only on the
   Beast mtor branch, not on local master. That is Paper 2 material, not
   Paper 1.

No other controlled-access dataset is needed for Paper 1. GTEx donor-level
genotypes are dbGaP controlled (`phs000424.v8.p2`) but are not used; the
paper uses the open-access expression file only.

## Traps and warnings

1. MSSM 0-byte stub: `human-h5ads/37a17b78-4864-4a42-b67b-31c00962795a.h5ad`
   can be a 0-byte stub. The real 36 GB copy is `mssm.h5ad` at the data
   root; its byte count matches the manifest exactly (36,092,670,231).
   If you download the Census files, verify each by exact byte size and
   treat a 0-byte MSSM file as a failed download, not as the data.
2. Census checksums: NO SHA-256 is published anywhere upstream for the
   CELLxGENE Census 2025-11-08 h5ads (checked release notes, Census API
   docs, curation API asset schema, S3 headers). The only fingerprint is
   the S3 multipart ETag, recorded per dataset in
   `data/manifest/human_census_2025_11_08_h5ads.json`. Verify by exact byte
   size, then compute and record a local `sha256sum` for your copy.
3. Yazar and Gao heart checksums: neither CELLxGENE nor GEO publishes a
   SHA-256 for these files. `fetch_data.py` verifies by exact byte size
   and prints the locally computed SHA-256 for you to record.
4. Beast disk: the old Beast disk holding all Agescape data
   (`/home/reza/projects/agescape-revision-data`, 280 GB) is 100 percent
   full with 1.7 GB free as of Dec 9, 2026. Never download data there. The 1 TB disk at
   `/home/reza/zfs-1tb` holds Connectome data only, no Agescape data.
5. Derived caches are NOT downloadable: `tmp_organs/` (146 GB on Beast,
   including the Gao heart 97 GB working copy, the Yazar cache 7.0 GB,
   block caches, and per-organ working dirs), `concordance-cache/` (1.7 GB),
   `matched-p1m/` (41 MB), and `mssm_conc_cache/` (223 MB) are regenerable
   by running the pipelines on the source datasets above. They are expensive
   to regenerate; budget the time and the disk.
6. Reference tables are committed: `data/reference/` (Ensembl 106,
   SenMayo, Zhang 2021) is in git with SHA-256 pinned in
   `data/reference/MANIFEST.json`. No download is needed for these.
