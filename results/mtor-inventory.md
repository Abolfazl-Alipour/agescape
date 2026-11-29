# mTOR trajectory test: dataset inventory (DRAFT, Phase 1 only)

Status: DRAFT inventory. No analysis was run. No file was edited except this new file. No branch was created. Repo state: master at commit 2fab807, checked 2026-11-29.

Correction note added 2026-11-29 after the first draft: a parallel worker created untracked results/mtor-diopt-raw-v9.1.json and results/mtor-prepare-genesets.py on 2026-11-29 (13:07 to 13:10). Those files were not present when the first draft was written. Section 3 point 5, section 13 point 10, section 15 point 9, and section 19 point 4 were corrected to use the DIOPT mapping. Nothing else in this file changed.

## 1. What this test is

1. Hyperfunction theory (Blagosklonny 2006) claims the mTOR driven developmental growth program stays on after development and causes aging. mTOR is a protein complex that senses nutrients and drives cell growth; mTORC1 is one of its two complexes.
2. The test reads mTORC1 activity through the MSigDB Hallmark mTORC1 signaling gene set, systematic name M5924, 200 genes, from Liberzon and colleagues 2015. MSigDB is the Molecular Signatures Database, a curated collection of gene sets. A gene set is a fixed list of genes that share a biological role.
3. Each donor gets one score per cell type. A cell type is a group of cells with a shared identity, for example cardiomyocyte (heart muscle cell) or astrocyte (a star shaped brain support cell).
4. Scores are compared across three age bins. Human bins are 20 to 39 years (young), 40 to 59 years (mature), and 60 plus years (old). Mouse bins are 3 months (young), 18 months (mature), and 30 months (old). Worm bins are day 1 (young), day 6 (mature), and day 14 (old). Fly bins are 30, 50, and 70 days (mature to old only).
5. Eligibility rule for a primary unit: at least 6 donors per age bin. Donor is the unit. A donor is one person, one mouse, or one animal. For worm and fly, one pool of many animals is the unit. Cells from the same donor are not independent replicates.
6. A donor counts for a cell type only with at least 20 cells of that type, matching the repo rule used in M9 and in the Gao and Yazar donor files. M9 is the repo milestone that tested a mouse derived aging signature in public human cohorts.

## 2. Terms used in this file

1. TMS means Tabula Muris Senis, the mouse single cell aging atlas.
2. DLPFC means dorsolateral prefrontal cortex, a region of the human frontal lobe.
3. PsychAD means the Psychiatric Genomics Consortium brain atlas project behind the DLPFC Lifespan Atlas.
4. HBCC means Human Brain Collection Core, one of the two brain banks in the PsychAD atlas. MSSM means Mount Sinai School of Medicine (Icahn School of Medicine at Mount Sinai), the other brain bank.
5. RADC means Rush Alzheimer Disease Center. SEA-AD means Seattle Alzheimer Disease Brain Cell Atlas.
6. snRNA-seq means single nucleus RNA sequencing, which sequences RNA from isolated nuclei. scRNA-seq means single cell RNA sequencing, which sequences RNA from whole cells. RNA is ribonucleic acid, the molecule that carries gene expression information.
7. UMI means unique molecular identifier, a barcode that marks one original RNA molecule so duplicates from copying can be removed.
8. H5AD means a Hierarchical Data Format file for annotated single cell data. RDS means an R data file. GCT means a Gene Cluster Text file, a matrix format for bulk expression data.
9. GEO means Gene Expression Omnibus, the public gene expression repository run by NCBI (National Center for Biotechnology Information). GSE is a GEO series accession. GSM is a GEO sample accession.
10. Synapse means the Synapse data platform run by Sage Bionetworks. ADKP means AD Knowledge Portal, the controlled access portal for Alzheimer disease data. DUA means data use agreement, the legal terms that govern controlled data.
11. GTEx means Genotype Tissue Expression, a project that measured bulk gene expression in many human tissues.
12. HCA means Human Cell Atlas, the project to map every human cell type. HRCA means Human Retina Cell Atlas.
13. FACS means fluorescence activated cell sorting, a method that sorts cells by fluorescent markers.
14. CLR means centered log ratio, a transform used for cell type fractions. BH means Benjamini Hochberg, a method that corrects p values for testing many hypotheses. FDR means false discovery rate.
15. DLPFC pseudobulk means summed single nucleus counts grouped by donor and cell type, so each donor and cell type pair becomes one bulk like sample.
16. Pool means a mixture of many animals processed as one library, used for worm and fly because one animal yields too few cells.
17. Post-mitotic means a cell that has permanently stopped dividing. Dividing means a cell that can still copy itself and produce daughter cells.
18. Confound means a second factor that moves together with age, so an age effect cannot be separated from that factor.
19. Primary means the dataset can carry the main test. Secondary means usable as a supporting test with stated limits. Exploratory means usable only for description or hypothesis generation, not for a verdict. Excluded means not usable for this test, with the reason stated.

## 3. Gene set coverage, checked in this inventory

1. Human gene set: MSigDB HALLMARK_MTORC1_SIGNALING (M5924), 200 genes, fetched from the MSigDB gene set page on 2026-11-29. The full symbol list is in section 12.
2. PsychAD DLPFC pseudobulk (data/external/dlpfc-atlas/lifespan_pseudobulk.rds, 34,890 genes): 192 of 200 genes are present. Missing 8 are ALDOA, ASNS, CYP51A1, EBP, EEF1E1, FKBP2, IFI30, NHERF1.
3. Mouse: the repo ortholog table data/reference/orthologs-mouse-human.csv gives a one to one mouse ortholog for 184 of the 200 human genes. 16 human genes have no row in that table: AK4, ALDOA, ATP5MC1, DHFR, ENO1, FDXR, G6PD, GAPDH, HSPE1, ITGB2, PNP, POLR3G, PPIA, SCD, SLC2A3, TES. Several of these have well known mouse orthologs (for example GAPDH maps to Gapdh), so the gap is a limit of the repo table, not proof that no ortholog exists. The table must be repaired before mouse scoring.
4. Of the 184 mapped mouse symbols, 176 are present in the TMS gene list (data/raw/tms_droplet_raw.h5ad, 20,138 genes). Absent 8 are Ddx39a, Eprs1, Ero1a, Hprt1, Nherf1, Niban1, Rab1a, Wars1. These may be symbol mismatches rather than true absences.
5. Worm and fly: a DIOPT version 9.1 mapping was built by a parallel worker on 2026-11-29 and is present as the untracked file results/mtor-diopt-raw-v9.1.json (not committed). It gives a best match fly ortholog for 191 of 200 human genes and a best match worm ortholog for 187 of 200. Missing fly 9: EBP, IGFBP5, INSIG1, M6PR, MLLT11, NIBAN1, STC1, UNG, XBP1. Missing worm 13: CACYBP, DDIT4, HMBS, IGFBP5, INSIG1, M6PR, MLLT11, NIBAN1, NUFIP1, PDAP1, PPP1R15A, SKAP2, XBP1. Presence of the mapped fly and worm symbols in the AFCA and worm count matrices is still NOT VERIFIED. scripts/build_reference_orthologs.py builds mouse to human and mouse to naked mole rat tables only. DIOPT is the Drosophila RNAi Screening Center Integrative Ortholog Prediction Tool.
6. Gao and Yazar are human, so the 200 human symbols apply directly. Gene presence in the Gao and Yazar count matrices was not rechecked in this pass; earlier repo work reports Gao has 248 of 271 present for a different gene list and Yazar has 271 of 271, so presence is expected to be high but the mTORC1 specific count is still open.

## 4. Verdict summary

| Dataset | Tissue | Young donors | Mature donors | Old donors | Verdict |
|---|---|---|---|---|---|
| Gao heart | Human heart, single nucleus | 20 | 53 | 44 | PRIMARY |
| Yazar blood | Human blood, single cell | 103 | 193 | 680 | PRIMARY |
| PsychAD DLPFC | Human brain, pseudobulk | 48 controls aged 20 to 39 | 73 controls | 77 controls | PRIMARY |
| Fly AFCA | Fly head and body, single nucleus pools | No young bin | 12 pools at 30 days | 12 pools at 70 days | PRIMARY for mature to old |
| HBCC DLPFC | Human brain, single nucleus | 24 aged 20 to 29 | 39 aged 40 to 59 | 10 aged 60 plus | SECONDARY |
| MSSM DLPFC | Human brain, single nucleus | 4 aged 20 to 29 | 54 aged 40 to 59 | 147 aged 60 plus | SECONDARY |
| Lung Integrated (M9) | Human lung, single cell | 50 | 40 | 29 | SECONDARY |
| Perez blood | Human blood, single cell | 72 | 14 | 13 | SECONDARY with sex caveat |
| HRCA retina | Human retina, single cell | 9 | 15 | 76 | SECONDARY |
| Lake kidney | Human kidney, single cell and single nucleus | 7 | 15 | 5 | SECONDARY |
| Muscle Perez | Human muscle, single nucleus | 6 young | No mature bin | 11 old | SECONDARY for young versus old only |
| TMS mouse | Mouse, 16 tissues, single cell | 1 to 4 per tissue at 3 months | 1 to 4 per tissue at 18 months | 1 to 4 per tissue at 30 months | EXPLORATORY |
| Worm Gao | Whole worm, single nucleus pools | 3 pools day 1 | 3 pools day 6 | 3 pools day 14 | EXPLORATORY |
| PBMC GSE213516 and GSE214546 | Human blood, single cell | No young bin | 3 and 11 donors aged 30 to 39 | 7 and 9 donors aged 60 plus | EXPLORATORY |
| Cui testis | Human testis, single cell | 4 | 18 | 3 | EXPLORATORY |
| De Man lung | Human lung, single cell | 12 in IPF atlas arm | 7 | 9 | EXPLORATORY |
| Zebrafish testis | Zebrafish testis, single cell | 2 fish at 5 months | 2 at 12 months | 4 at 27 months | EXPLORATORY |
| TS2 blood | Human blood, single cell | 7 | 11 | 4 | EXPLORATORY |
| Ovary Jin | Human ovary, single nucleus | 4 young | No mature bin | 4 reproductively aged | EXPLORATORY |
| SEA-AD DLPFC | Human brain, single nucleus | 1 | 2 | 18 | EXCLUDED |
| RADC DLPFC | Human brain, single cell | 0 | 0 | 18 | EXCLUDED |
| Guilliams liver | Human liver, single cell | 1 | 4 | 5 | EXCLUDED |
| Ovary postmenopausal | Human ovary, single cell | 0 | 0 | 28 aged 50 to 84 | EXCLUDED |
| NMR spleen | Naked mole rat spleen, single cell | 3 animals aged 2 years | No mature bin | 4 animals aged 24 years | EXCLUDED as primary |
| Roux worm | Whole worm, single cell | Technical replicates only | Technical replicates only | Technical replicates only | EXCLUDED as primary |
| GTEx v8 | Human bulk tissues | Hundreds per tissue | Hundreds per tissue | Hundreds per tissue | EXCLUDED, bulk assay |
| Skin fibroblasts, bone marrow HSC, RPE bulk | Human bulk | Small | Small | Small | EXCLUDED, bulk assay |
| Jia heart | Human heart, single nucleus | Not acquired | Not acquired | Not acquired | EXCLUDED, not acquired |
| Kedlian muscle | Human muscle, single nucleus | Not acquired | Not acquired | Not acquired | EXCLUDED, not acquired |
| Methylation cohorts | Human bulk methylation arrays | 1,000 profiles total | 1,000 profiles total | 1,000 profiles total | EXCLUDED, wrong data type |
| Rat, cynomolgus, macaque, AnAge | Various | Not usable | Not usable | Not usable | EXCLUDED, see section 10 |

Notes on the table: donor counts are per dataset as verified in sections 5 to 10. Young, mature, and old use the bins in section 1 unless stated otherwise. Fly mature means 30 days and old means 70 days. Worm counts are pools, not animals.

## 5. Mouse Tabula Muris Senis (TMS)

Source files read: data/raw/tms_droplet_raw.h5ad (245,389 cells, 20,138 genes), data/interim/m1-qc-cleaned-Heart_and_Aorta.h5ad, data/manifest/tms_droplet_raw.json, data/manifest/tms_facs_brain_nonmyeloid.json. Method: direct read of the cell metadata table in backed mode with the agescape Python environment.

1. Tissues present: 16 tissues. Bladder, Fat, Heart and Aorta, Kidney, Large Intestine, Limb Muscle, Liver, Lung, Mammary Gland, Marrow, Pancreas, Skin, Spleen, Thymus, Tongue, Trachea. There is NO mouse brain in the data present on Beast. The claim of no mouse brain is CONFIRMED for all data files present in the repo.
2. A manifest exists for a TMS FACS Brain Non-Myeloid file (data/manifest/tms_facs_brain_nonmyeloid.json, 7,249 cells, ages 3, 18, and 24 months, downloaded 2026-10-11). The file itself is NOT present in data/raw or data/interim, and the manifest notes that no pipeline script reads it. It cannot be used unless it is re-downloaded.
3. Ages present: 1, 3, 18, 21, 24, and 30 months. The test bins use 3, 18, and 30 months. Ages 1 and 21 months are extra arms that exist in the data but are outside the stated bins.
4. Donors: 23 mice in total. Per age: 2 mice at 1 month, 7 at 3 months, 4 at 18 months, 2 at 21 months, 4 at 24 months, 4 at 30 months. No tissue has more than 4 donors in any single age bin. No TMS tissue meets the 6 donor primary rule in any age bin.
5. Sex is confounded with age. Cell counts by age and sex: 1 month is all male (25,980 cells), 3 months is mixed (23,693 female, 21,909 male), 18 months is mixed (21,841 female, 22,804 male), 21 months is all female (35,828 cells), 24 months is all male (37,660 cells), 30 months is all male (55,674 cells). The 30 month old bin is all male, so a sex effect cannot be separated from an old age effect.
6. Donors per tissue per age (from the raw droplet file):

| Tissue | 1 month | 3 months | 18 months | 21 months | 24 months | 30 months |
|---|---|---|---|---|---|---|
| Bladder | 1 | 3 | 1 | 0 | 3 | 0 |
| Fat | 0 | 0 | 3 | 2 | 0 | 1 |
| Heart and Aorta | 1 | 1 | 3 | 2 | 2 | 2 |
| Kidney | 2 | 3 | 3 | 2 | 2 | 4 |
| Large Intestine | 0 | 0 | 0 | 0 | 0 | 3 |
| Limb Muscle | 2 | 2 | 4 | 2 | 4 | 2 |
| Liver | 2 | 3 | 1 | 1 | 2 | 3 |
| Lung | 2 | 4 | 4 | 2 | 0 | 4 |
| Mammary Gland | 0 | 2 | 2 | 2 | 0 | 0 |
| Marrow | 2 | 2 | 4 | 2 | 4 | 3 |
| Pancreas | 0 | 0 | 2 | 2 | 1 | 3 |
| Skin | 0 | 0 | 1 | 2 | 0 | 0 |
| Spleen | 1 | 2 | 2 | 2 | 2 | 4 |
| Thymus | 0 | 1 | 2 | 2 | 1 | 0 |
| Tongue | 2 | 3 | 1 | 0 | 3 | 0 |
| Trachea | 0 | 2 | 0 | 0 | 0 | 0 |

7. Heart cardiomyocytes: 334 cells in total across all ages. Donors per age with any cardiomyocyte cells: 1 at 1 month, 1 at 3 months, 2 at 18 months, 2 at 21 months, 2 at 24 months, 2 at 30 months. Cells per donor: 3 months, mouse 3-F-56, 47 cells; 18 months, 18-F-50, 43 cells and 18-M-53, 9 cells; 24 months, 24-M-58, 12 cells (14 in raw file, 12 after quality control) and 24-M-59, 13 cells; 30 months, 30-M-2, 79 cells and 30-M-3, 3 cells.
8. Claim check: the task claim was 5 cardiomyocyte donors (1 young, 3 mature, 1 old). The total of 5 is correct. The split depends on the filter. With a 20 cell per donor filter and mature defined as 18 to 24 months, the counts are 1 young (3 months), 3 mature (1 at 18 months plus 2 at 21 months, 0 at 24 months), and 1 old (30 months), which matches the claim exactly. Without any cell filter and with mature defined as 18 months only, the counts are 1 young, 2 mature, and 2 old. Either way the numbers are far below the 6 donor rule.
9. Other heart cell types, donors per age (3, 18, 24, 30 months): cardiac neuron 1, 3, 0, 2; endocardial cell 1, 3, 2, 2; endothelial cell of coronary artery 1, 3, 2, 2; fibroblast of cardiac tissue 1, 3, 2, 2; leukocyte 1, 3, 2, 2; smooth muscle cell 1, 3, 2, 2; mast cell 0, 2, 1, 1. No heart cell type reaches 6 donors in any bin.
10. Post-mitotic versus dividing: cardiomyocytes, cardiac neurons, and smooth muscle cells are post-mitotic in adult mouse heart. Endothelial cells, fibroblasts, leukocytes, and mast cells divide. The dividing immune and stromal types are the better powered ones in this dataset, but they are still capped at 3 donors per bin.
11. Access: public, Figshare release, file present on Beast. Single cell droplet data.
12. Verdict: EXPLORATORY for every tissue and cell type. Reasons: no tissue reaches 6 donors per age bin, sex is confounded with age (old bin all male), and cardiomyocyte counts per donor are 3 to 79 cells, which is thin for a 200 gene score. Usable only for descriptive trajectories and for checking direction against the human primary datasets.

## 6. Human Gao heart (William Gao, Genome Biology 2026, single nucleus)

Source files read: results/followup-between-subject-gao-donors.csv (1,547 donor by cell type rows), results/followup-mature-between-subject-gao-donors.csv (1,440 rows), results/followup-organ-17-heart-gao-donors.csv (299 donors screened), reports/followup-11pt-block10-benchmark.md.

1. The dataset is a meta analysis of 7 heart studies: Chaffin 2022, Koenig 2022, Kuppe 2022, Penn, Sim 2021, Simonson 2023, and ENCODE v4 (Snyder). Technology is 10x 3 prime version 3 for most studies and 10x Multiome version 1 for ENCODE v4. Multiome means RNA and chromatin accessibility measured in the same nucleus.
2. Donors: 117 in total after screening (299 screened, 117 included as exact adult left ventricle donors). Age bins: 20 young (20 to 39 years), 53 mature (40 to 59 years), 44 old (60 to 91 years). The claimed 117 donors with 20 young, 53 mature, and 44 old is CONFIRMED exactly.
3. Cardiomyocyte donors with at least 20 cells: 115 in total (20 young, 53 mature, 42 old). Two old donors have fewer than 20 cardiomyocyte cells. The claimed 109 donors with at least 20 cells is CORRECTED: 109 is the cardiomyocyte donor count in the mature only rerun file (age 30 and above), in which 107 donors have at least 20 cells. The full cohort number is 115, and the 11pt block 10 benchmark report also uses 115 cardiomyocyte donors.
4. Cardiomyocyte cell counts (donors with at least 20 cells): young median 1,644 cells (range 32 to 5,072), mature median 2,573 cells (range 23 to 8,267), old median 1,740 cells (range 80 to 5,414). Total cardiomyocyte cells: 38,760 young, 141,270 mature, 87,540 old.
5. Sex in cardiomyocyte donors with at least 20 cells: young 5 female and 15 male, mature 23 female and 30 male, old 19 female and 23 male. The young bin is male heavy.
6. Study mix in cardiomyocyte donors with at least 20 cells: young is 1 Chaffin, 11 ENCODE, 5 Koenig, 2 Penn, 1 Sim; mature is 9 Chaffin, 25 ENCODE, 6 Koenig, 3 Kuppe, 2 Penn, 2 Sim, 6 Simonson; old is 6 Chaffin, 18 ENCODE, 12 Koenig, 1 Kuppe, 3 Penn, 2 Simonson. ENCODE v4 is the largest single study in every bin. Study must be a covariate.
7. Known confound: an earlier repo audit (reports/followup-11pt-block1-residual-dispersion.md) found heavy ambient RNA soup in ENCODE cardiomyocyte data, meaning free floating heart muscle RNA contaminates other nuclei, especially in old ENCODE donors. Ambient RNA is RNA that leaked from broken cells into the surrounding fluid. This affects Myeloid nuclei most and must be checked for the mTORC1 score.
8. Other heart cell types, donors with at least 20 cells per bin (young, mature, old): Adipocyte 5, 24, 17; Endocardial 17, 35, 35; Endothelial 19, 50, 42; Epicardial 4, 9, 11; Fibroblast 20, 53, 44; LEC (lymphatic endothelial cell) 7, 26, 29; Lymphoid 19, 52, 42; Mast 15, 34, 24; Myeloid 20, 53, 44; Neuronal 18, 47, 37; Pericyte 20, 53, 44; vSMC (vascular smooth muscle cell) 20, 52, 43. All_LV_Nuclei (all left ventricle nuclei pooled) is 20, 53, 44 but is not a cell type.
9. Post-mitotic versus dividing: cardiomyocytes are post-mitotic in adult human heart. Fibroblasts, endothelial cells, pericytes, smooth muscle cells, and immune types divide. The post-mitotic cardiomyocyte is the headline cell type for hyperfunction theory in heart.
10. Access: public, from published studies and ENCODE. Single nucleus data.
11. Verdict: PRIMARY. Cardiomyocyte is the headline primary unit (20, 53, 42 donors with at least 20 cells). Fibroblast, Myeloid, Pericyte, Endothelial, Endocardial, Lymphoid, and vSMC also meet the 6 donor rule in all three bins and are primary secondary units within this dataset. Adipocyte, Epicardial, and LEC fail the young bin (5, 4, and 7 donors; Epicardial young is 4) and are exploratory for the young bin only.

## 7. Human Yazar blood (single cell)

Source file read: results/followup-between-subject-yazar-donors.csv (22,922 donor by cell type rows). Method: aggregation of that file.

1. Donors: 981 distinct donor identifiers. Age bins: 103 young (20 to 39 years), 193 mature (40 to 59 years), 680 old (60 to 97 years), plus 5 donors aged 19 years in a separate under 20 bin. The 19 year olds are excluded from the test bins.
2. One open check: donor identifiers take the form of paired numbers (for example 1000_1001). All repo analyses treat one identifier as one donor, and sex and age attach per identifier. Whether each identifier is one person or a pooled pair was NOT resolved in this pass and must be confirmed from the Yazar source before the test treats the identifier as the unit. The file marks exactly 981 rows as pooled, and those are exactly the 981 All_Cells aggregate rows, one per donor identifier.
3. Technology: 10x 3 prime version 2, one technology for all rows. Samples were processed in 75 pools (pool_number is the batch label). Pool must be a covariate.
4. Sex in All_Cells rows: young 57 female and 46 male, mature 118 female and 75 male, old 387 female and 293 male. Sex balance is acceptable in all bins.
5. Cell types: 29 types. Donors with at least 20 cells per bin (young, mature, old) for the main types: CD14 positive monocyte 49, 101, 340; CD14 low CD16 positive monocyte 14, 51, 227; central memory CD4 positive alpha beta T cell 103, 193, 679; central memory CD8 positive alpha beta T cell 43, 77, 170; effector memory CD4 positive alpha beta T cell 84, 156, 455; effector memory CD8 positive alpha beta T cell 101, 188, 672; gamma delta T cell 50, 67, 210; memory B cell 81, 137, 392; mucosal associated invariant T cell 33, 27, 50; naive B cell 94, 178, 567; naive thymus derived CD4 positive alpha beta T cell 103, 191, 675; naive thymus derived CD8 positive alpha beta T cell 103, 172, 392; natural killer cell 103, 192, 677; regulatory T cell 63, 117, 423; transitional stage B cell 68, 109, 312; CD4 positive alpha beta cytotoxic T cell 13, 44, 223; CD16 negative CD56 bright natural killer cell 7, 7, 19. Small types that fail the young bin: conventional dendritic cell 0, 0, 6; plasmablast 1, 5, 8; plasmacytoid dendritic cell 0, 1, 2; platelet 0, 1, 1; double negative thymocyte 0, 1, 0.
6. Total cells per bin (donors with at least 20 cells): young 137,316 cells, mature 249,941 cells, old 854,986 cells. The old bin dominates the cell count because it has 680 donors.
7. Post-mitotic versus dividing: blood cells divide or turn over continuously. Naive and memory T cells, B cells, monocytes, and natural killer cells are all dividing or short lived populations. No post-mitotic cell type exists in blood. This matters for hyperfunction theory because the theory is about a growth program that stays on; in dividing cells the score may track proliferation rather than aging alone. Proliferation means cell division.
8. Access: public, OneK1K cohort (Yazar and colleagues 2022). Single cell data.
9. Verdict: PRIMARY for the well powered types (all types listed in point 5 with at least 6 young donors). The dataset is the strongest human blood test in the repo. The donor identifier check in point 2 must be closed before the test runs.

## 8. Human brain PsychAD DLPFC Lifespan Atlas

Source files read: data/external/dlpfc-atlas/lifespan_pseudobulk.rds (539 megabytes, read with R), report/m10-dlpfc-lifespan-atlas.md, notes/adkp-data-use-verification.md, results/m10-cohort-summary.csv, results/followup-mature-psychad-m10-cohort-summary.csv, results/m9-m10-donor-overlap-audit.csv.

1. Access status: PRESENT ON BEAST. The file data/external/dlpfc-atlas/lifespan_pseudobulk.rds is on Beast now. No Synapse pull is needed for this test. The source is Synapse syn52396927 (atlas) and syn62064518 (pseudobulk), controlled access under the AD Knowledge Portal DUA. Only aggregate results may be shared; per donor plots and donor identifiers must not be committed to Git.
2. Content: a SingleCellExperiment object with 34,890 genes and 284 donors, with 27 assays, one assay per cell type. An assay here is one donor by cell type count matrix inside the object.
3. Donors: 284 in total, ages 0.2 to 97 years. Age bins for all 284 donors: 53 under 20 years, 30 aged 20 to 29, 24 aged 30 to 39, 95 aged 40 to 59, 82 aged 60 plus. Donors under 30 years total 83 (53 plus 30). The claimed 83 donors under 30 is CONFIRMED.
4. The claimed 284 control donors is CORRECTED. The file has a Control flag; 251 donors carry value 1 and 33 carry value 0. The M10 analysis used all 284 donors. Control only age bins: 53 under 20, 27 aged 20 to 29, 21 aged 30 to 39, 73 aged 40 to 59, 77 aged 60 plus. For the test bins, controls only are 48 young (20 to 39), 73 mature (40 to 59), and 77 old (60 plus). The 33 non control donors must be excluded or their exclusion reason documented before the test runs.
5. Brain banks: HBCC 172 donors (53 under 20, 27 aged 20 to 29, 17 aged 30 to 39, 60 aged 40 to 59, 15 aged 60 plus) and MSSM 112 donors (0 under 20, 3 aged 20 to 29, 7 aged 30 to 39, 35 aged 40 to 59, 67 aged 60 plus).
6. Sex: 87 female and 197 male overall. Control only young bin (20 to 39) is 14 female and 34 male. The atlas is male heavy, especially in the young bin.
7. Cell types (27 assays): EN_L2_3_IT, EN_L3_5_IT_1, EN_L3_5_IT_2, EN_L3_5_IT_3, EN_L5_6_NP, EN_L5_ET, EN_L6B, EN_L6_CT, EN_L6_IT_1, EN_L6_IT_2, IN_ADARB2, IN_LAMP5_LHX6, IN_LAMP5_RELN, IN_PVALB, IN_PVALB_CHC, IN_SST, IN_VIP, Astro, OPC, Oligo, Micro, PVM, Adaptive, VLMC, SMC, PC, Endo. EN means excitatory neuron, IN means inhibitory neuron, Astro means astrocyte, OPC means oligodendrocyte precursor cell, Oligo means oligodendrocyte, Micro means microglial cell, PVM means perivascular macrophage, SMC means smooth muscle cell, PC means pericyte, Endo means endothelial cell.
8. Donor presence per assay (donors with any counts above zero): Astro 284, OPC 284, IN_VIP 283, Micro 283, EN_L2_3_IT 281, PC 281, IN_SST 280, IN_LAMP5_RELN 280, Endo 280, IN_PVALB 279, VLMC 279, Oligo 277, EN_L3_5_IT_2 275, IN_LAMP5_LHX6 275, EN_L3_5_IT_3 274, IN_ADARB2 274, EN_L3_5_IT_1 273, IN_PVALB_CHC 273, EN_L6_CT 268, EN_L5_6_NP 261, PVM 259, EN_L6B 257, Adaptive 242, EN_L6_IT_2 240, SMC 238, EN_L5_ET 131. EN_L5_ET (extratelencephalic projecting neuron) is sparse: only 131 donors have any counts, and its median column sum is zero. Per assay per age bin presence was not computed in this pass and should be checked for EN_L5_ET before scoring it.
9. mTORC1 genes: 192 of 200 present (section 3, point 2).
10. Post-mitotic versus dividing: neurons (all EN and IN types) are post-mitotic in adult brain. Astrocytes, oligodendrocytes, OPCs, microglia, pericytes, smooth muscle cells, endothelial cells, and perivascular macrophages divide. The post-mitotic neuron types are the headline cell types for hyperfunction theory in brain.
11. Overlap warning: the M9 HBCC and MSSM cohorts are largely the same donors as this atlas (exact identifier overlap 131 of 134 HBCC donors and 103 of 214 MSSM donors, per results/m9-m10-donor-overlap-audit.csv). PsychAD, HBCC, and MSSM must NOT be treated as three independent replications.
12. Verdict: PRIMARY, using controls only (251 donors; test bins 48, 73, 77). This is the primary human brain test. Blockers to close first: confirm the 33 non control donors and exclude them, and check per assay per bin presence for EN_L5_ET.

## 9. Human brain HBCC DLPFC (M9 cohort)

Source files read: results/m9-donor-cell-counts-prethreshold.csv, results/reviewer-phase2-human-age-distributions.csv, results/m9-cohort-summary.csv, results/m9-m10-donor-overlap-audit.csv.

1. Donors: 134 in the prethreshold file, ages 2 to 85 years. Age bins: 46 under 20, 39 aged 20 to 39, 39 aged 40 to 59, 10 aged 60 plus. Adults only (age 20 and above) total 88. Donors aged 30 and above total 64. Donors aged 20 to 29 total exactly 24 (ages 20, 20, 20, 21, 21, 22, 22, 22, 23, 23, 23, 23, 24, 24, 24, 25, 26, 26, 26, 27, 27, 27, 28, 28).
2. Claim check: the task claim was 24 donors aged 20 to 29 of 88 total, 64 mature. CONFIRMED with definitions stated: 88 is the adult only total, 64 is the count aged 30 and above, and 24 is the exact 20 to 29 count. The total including children is 134, not 88.
3. Cell types: 25 types. Donors with at least 20 cells per bin (young 20 to 39, mature 40 to 59, old 60 plus) for the main types: GABAergic neuron 33, 29, 9; L2/3 intratelencephalic projecting glutamatergic neuron 36, 35, 10; L2/3-6 intratelencephalic projecting glutamatergic neuron 36, 35, 9; L5/6 near projecting glutamatergic neuron 21, 28, 9; L6 corticothalamic projecting glutamatergic cortical neuron 24, 29, 9; L6 intratelencephalic projecting glutamatergic neuron 24, 28, 7; L6b glutamatergic neuron of the primary motor cortex 22, 22, 7; VIP GABAergic cortical interneuron 35, 35, 10; astrocyte 38, 39, 9; endothelial cell 37, 36, 9; lamp5 GABAergic cortical interneuron 35, 34, 10; microglial cell 36, 36, 10; oligodendrocyte 39, 39, 10; oligodendrocyte precursor cell 38, 39, 10; pericyte 29, 30, 7; pvalb GABAergic cortical interneuron 35, 35, 10; sst GABAergic cortical interneuron 35, 37, 10; vascular leptomeningeal cell 23, 17, 6. Small types fail the old bin: T cell 2, 0, 0; natural killer cell 1, 0, 0; plasma cell 1, 0, 0; perivascular macrophage 11, 3, 1; smooth muscle cell 3, 5, 2.
4. Sex: 85 male and 49 female.
5. This cohort is a CELLxGENE Census slice (2025-11-08) of the same underlying samples as the PsychAD atlas. Exact identifier overlap with PsychAD is 131 of 134 donors. It is NOT independent of PsychAD.
6. Access: public CELLxGENE data. Single cell data summarized as donor by cell type counts in the repo; the source H5AD files are not in the repo, only the manifest data/manifest/human_census_2025_11_08_h5ads.json.
7. Verdict: SECONDARY. Reasons: the old bin has only 10 donors, and the cohort overlaps PsychAD almost completely, so it adds no independent replication. Usable as a single cell cross check of the PsychAD pseudobulk result, not as a separate vote.

## 10. Human brain MSSM DLPFC (M9 cohort)

Source files read: results/m9-donor-cell-counts-prethreshold.csv, results/reviewer-phase2-human-age-distributions.csv, results/m9-cohort-summary.csv, results/m9-m10-donor-overlap-audit.csv.

1. Donors: 214 in the prethreshold file, ages 19 to 89 years. Age bins: 1 under 20, 12 aged 20 to 39, 54 aged 40 to 59, 147 aged 60 plus. Donors aged 20 to 29 total exactly 4 (ages 20, 24, 27, 28).
2. Claim check: the task claim was 4 donors aged 20 to 30 of 213 total. CONFIRMED for the 20 to 29 slice (exactly 4). The total differs by file: 214 in the prethreshold file, 213 in the cell fraction file (results/reviewer-phase2-human-age-distributions.csv), and 212 in the expression vector file. The 1 to 2 donor difference across files is not resolved in this pass.
3. Cell types: 25 types, same list as HBCC. Donors with at least 20 cells per bin (young 20 to 39, mature 40 to 59, old 60 plus) for the main types: GABAergic neuron 10, 42, 103; L2/3 intratelencephalic projecting glutamatergic neuron 12, 49, 138; L2/3-6 intratelencephalic projecting glutamatergic neuron 12, 51, 134; L5/6 near projecting glutamatergic neuron 3, 24, 61; L6 corticothalamic projecting glutamatergic cortical neuron 8, 31, 88; L6 intratelencephalic projecting glutamatergic neuron 5, 31, 90; L6b glutamatergic neuron of the primary motor cortex 2, 21, 52; VIP GABAergic cortical interneuron 12, 49, 136; astrocyte 12, 51, 144; endothelial cell 8, 24, 59; lamp5 GABAergic cortical interneuron 11, 44, 124; microglial cell 11, 52, 136; oligodendrocyte 12, 53, 145; oligodendrocyte precursor cell 12, 52, 145; pericyte 7, 26, 52; pvalb GABAergic cortical interneuron 12, 46, 131; sst GABAergic cortical interneuron 11, 49, 117; vascular leptomeningeal cell 6, 8, 29.
4. Sex: 132 male and 82 female.
5. Overlap with PsychAD: 103 of 214 donors match by exact identifier with concordant age and sex. The MSSM arm of PsychAD has only 112 donors, so the M9 MSSM cohort is larger than the PsychAD MSSM arm and is not a strict subset of it.
6. Access: public CELLxGENE data, same status as HBCC.
7. Verdict: SECONDARY. Reasons: the young bin has only 12 donors aged 20 to 39 (4 aged 20 to 29), so the young versus mature contrast is thin, and the cohort overlaps PsychAD substantially. Usable as a mature versus old test and as a single cell cross check, not as an independent young bin replication.

## 11. Human brain SEA-AD DLPFC (M9 cohort)

Source files read: results/m9-donor-cell-counts-prethreshold.csv, results/reviewer-phase2-human-age-distributions.csv, results/m9-cohort-summary.csv.

1. Donors: 21, ages 29 to 89 years. Age bins: 1 young (age 29), 2 mature (40 to 59), 18 old (60 plus). The claimed about 1 donor under 30 is CONFIRMED exactly (1 donor, age 29).
2. Cell types: 18 types with a different annotation set from HBCC and MSSM, including L2/3-6 intratelencephalic projecting glutamatergic neuron, L5 extratelencephalic projecting glutamatergic cortical neuron, VIP GABAergic cortical interneuron, astrocyte of the cerebral cortex, microglial cell, oligodendrocyte, oligodendrocyte precursor cell, pvalb GABAergic cortical interneuron, sst GABAergic cortical interneuron, and vascular leptomeningeal cell. Donors with at least 20 cells per bin (young, mature, old) are 1, 2, and 18 for almost every type (endothelial cell is 0, 1, 11; vascular leptomeningeal cell is 1, 1, 16).
3. Cell counts are large in the old bin (for example oligodendrocyte 37,280 cells from 18 old donors) but the young bin has a single donor, so no young versus old contrast is possible.
4. Sex: 11 female and 10 male.
5. Access: public CELLxGENE data, same status as HBCC.
6. Verdict: EXCLUDED as a primary or secondary test. Reason: the young bin has 1 donor and the mature bin has 2 donors. Usable only as an old bin reference set, not for any age contrast.

## 12. Human brain RADC DLPFC (M9 cohort)

Source files read: results/m9-donor-cell-counts-prethreshold.csv, results/reviewer-phase2-human-age-distributions.csv, results/m9-cohort-summary.csv.

1. Donors: 18, ages 64 to 89 years only. All 18 are in the old bin. The earlier finding of ages 64 to 89 only is CONFIRMED exactly.
2. Cell types: 24 types, same annotation set as HBCC and MSSM. Donors with at least 20 cells (all old): L2/3 intratelencephalic projecting glutamatergic neuron 18, L2/3-6 intratelencephalic projecting glutamatergic neuron 18, VIP GABAergic cortical interneuron 18, astrocyte 18, oligodendrocyte 18, oligodendrocyte precursor cell 18, microglial cell 17, lamp5 GABAergic cortical interneuron 17, pvalb GABAergic cortical interneuron 17, sst GABAergic cortical interneuron 16, GABAergic neuron 15, L6 intratelencephalic projecting glutamatergic neuron 14, L6 corticothalamic projecting glutamatergic cortical neuron 13, endothelial cell 11, pericyte 11, L5/6 near projecting glutamatergic neuron 10, L6b glutamatergic neuron of the primary motor cortex 9, vascular leptomeningeal cell 6, smooth muscle cell 3, perivascular macrophage 2.
3. Sex: 11 female and 7 male.
4. Access: public CELLxGENE data, same status as HBCC.
5. Verdict: EXCLUDED. Reason: no young bin and no mature bin exist, so no age contrast is possible. Usable only as an old bin reference set.

## 13. Worm Gao atlas (Shihong Gao, Nature Aging 2024, GEO GSE229022)

Source files read: results/extended-worm-vector-donors.csv, results/extended-worm-sample-design.csv, results/extended-worm-vector-platform-audit.csv, results/extended-worm-vector-global-platform-audit.csv, notes/extended-analysis-methods.md, notes/extended-dataset-inventory.md, data/manifest/worm_gao_integrated.json.

1. Design: whole animal single nucleus atlas of wild type N2 worms fed OP50 bacteria. Normal aging arm only; other genotypes, food conditions, and early day variants are excluded.
2. Units: 12 pools in total, 3 pools per age. Each pool holds nuclei from about 2,000 worms. Pool is the unit; cells within a pool are not independent replicates. Pool identifiers: day 1 N2D1, N2D1R, N2OPD1; day 6 N2D6, N2D6R, N2D6R2; day 12 N2D12, N2D12R, N2D12R2; day 14 N2D14, N2D14R, N2D14R2.
3. Ages: days 1, 6, 12, and 14. The task bins use day 1 (young), day 6 (mature), and day 14 (old). Day 12 is an extra arm. Day 12 was omitted from the task description but is present in the data.
4. Total cells per pool: day 1 pools hold 6,526, 8,169, and 8,041 cells; day 6 pools hold 13,071, 7,399, and 6,945 cells; day 12 pools hold 7,265, 8,744, and 6,894 cells; day 14 pools hold 3,213, 2,085, and 1,983 cells. Day 14 has far fewer cells (7,281 total versus 22,736 to 27,415 at the other ages), which lowers detection of rare types at old age.
5. Platform confound, CONFIRMED: libraries were sequenced on NextSeq 2000 or NovaSeq 6000. Day 1 libraries are all NovaSeq 6000 (platform NextSeq fraction 0.0). Days 6, 12, and 14 are mixed, with NextSeq fractions 0.65, 0.69, and 0.65. Age and platform are therefore confounded for the day 1 versus later comparison. Day 6 includes both platforms and is the less confounded reference. The repo platform audit reports that with a day 1 reference the global effect is plus 1.68 standard deviations over 14 days, but with a day 6 reference it falls to plus 0.53 standard deviations and loses significance. The mTORC1 test must use platform as a covariate and must report the day 6 reference sensitivity.
6. Cell types: 12 types. Pools present per age (day 1, day 6, day 12, day 14): ARSC 3, 3, 3, 3; Coelomocyte 2, 1, 3, 0; Embryonic cells 3, 3, 3, 3; Germline 3, 3, 3, 3; Gonadal sheath cell 3, 3, 3, 0; Hypodermis 3, 3, 3, 3; Intestine 3, 3, 3, 3; Muscle 3, 3, 3, 3; Neuron 3, 3, 3, 3; Pharynx 3, 3, 3, 3; Spermatheca 3, 3, 2, 0; Vulva uterus 3, 3, 3, 2. Coelomocyte, Gonadal sheath cell, and Spermatheca have zero pools at day 14 and cannot be tested at old age.
7. Total cells per type per age: Neuron 626, 1,021, 1,377, 340; Muscle 877, 920, 1,172, 347; Pharynx 223, 324, 234, 93; Intestine 568, 623, 479, 168; Hypodermis 1,692, 1,527, 1,862, 582; Germline 15,116, 20,227, 8,916, 3,576. Germline dominates the cell count at young ages.
8. Post-mitotic versus dividing: adult C. elegans somatic cells are post-mitotic, including Neuron, Muscle, Pharynx, Hypodermis, and Intestine. The Germline divides throughout adult life, and Embryonic cells are the dividing early population. The post-mitotic Neuron, Muscle, and Pharynx are the headline types for hyperfunction theory in worm, and all three have 3 pools at every age.
9. Data location: the integrated Seurat object is 8.2 gigabytes at GEO GSE229022 (data/manifest/worm_gao_integrated.json). The local data/interim/worm-gao-integrated.h5ad file is 4 kilobytes and is a placeholder, not the data. The repo analyses used the donor level summary files listed above. Re-scoring mTORC1 from raw counts would need the Seurat object or the GEO count matrices.
10. Verdict: EXPLORATORY. Reasons: only 3 pools per age, below the 6 unit rule; platform is confounded with age; day 14 cell yield is low; three cell types are missing at day 14; and worm ortholog presence in the count matrix is still unverified (a DIOPT mapping now exists, see section 3, point 5). Usable for a descriptive trajectory and for a platform adjusted sensitivity check, not for a verdict.

## 14. Worm Roux atlas (GEO GSE208154)

Source files read: results/extended-roux-vector-libraries.csv, data/manifest/worm_roux_atlas.json, notes/extended-dataset-inventory.md.

1. Design: whole animal single cell atlas, ages days 1, 3, 5, 8, 11, and 15.
2. Units: 2 libraries per age, labeled technical replicates by GEO. There are no biological replicate animals per age. Day 15 holds only 219 cells after the authors processing.
3. Verdict: EXCLUDED as a primary or secondary test. Reason: technical replicates cannot support a donor level significance test. Usable only as descriptive support for the Gao worm trajectory.

## 15. Fly Aging Fly Cell Atlas (AFCA, GEO GSE218661)

Source files read: data/raw/afca/afca-head.h5ad (289,981 cells, 15,992 genes), data/raw/afca/afca-body.h5ad (276,273 cells, 15,992 genes), results/extended-afca-vector-donors.csv, data/manifest/afca_head.json, data/manifest/afca_body.json, notes/extended-dataset-inventory.md.

1. Ages in the AFCA study: 30, 50, and 70 days only. The claim that AFCA has ages 30, 50, and 70 only is CONFIRMED for the AFCA dataset column. The released files also contain 5 day cells: head file 100,311 cells aged 5 days, body file 96,594 cells aged 5 days. Every 5 day cell carries dataset value FCA (Fly Cell Atlas, the earlier study) and every 30, 50, and 70 day cell carries dataset value AFCA. Age and study of origin are perfectly confounded for any 5 day versus 30 day comparison.
2. Units: 36 age by sex pools measured in both head and body, that is 12 pools per age (6 female, 6 male) at each of 30, 50, and 70 days. Pool identifiers are AFCA_female_30_S1 to S6, AFCA_male_30_S1 to S6, and the same pattern at 50 and 70 days. Pool is the unit.
3. Cell types: 115 in total, 70 in head and 45 in body. Head types include brain neurons (Johnston organ neuron; T neurons T2, T2a, T3, T4/T5; lamina monopolar neurons L1 to L5; medullary intrinsic neurons Mi1, Mi4, Mi9, Mi15; transmedullary neurons Tm1 to Tm9; Kenyon cells alpha/beta, alpha prime/beta prime, gamma; olfactory receptor neuron; photoreceptor cells R7 and R8; outer photoreceptor cell; cone cell) and glia (adult brain cell body glial cell, adult brain perineurial glial cell, ensheathing glial cell, lamina epithelial and marginal glial cell, optic chiasma glial cell, reticular neuropil associated glial cell, subperineurial glial cell, optic lobe associated cortex glial cell).
4. Pools present per head cell type per age (30, 50, 70 days) for the best powered types: Johnston organ neuron 12, 12, 12; columnar neuron T1 12, 12, 12; cone cell 12, 12, 12; adult brain perineurial glial cell 12, 12, 12; adult lamina epithelial and marginal glial cell 12, 12, 12; ensheathing glial cell 12, 12, 12; epithelial cell of head 12, 12, 12; gamma Kenyon cell 12, 12, 12; medullary intrinsic neuron Mi1 12, 12, 12; olfactory receptor neuron 12, 12, 12; outer photoreceptor cell 12, 12, 12; alpha/beta Kenyon cell 11, 12, 12; lamina monopolar neuron L1 11, 12, 11; lamina monopolar neuron L2 11, 12, 12; photoreceptor cell R8 11, 12, 11. Many rarer neuron types have 0 to 6 pools at one or more ages (for example T neuron T4/T5 has 0, 1, 0 pools and lamina wide field 1 neuron has 0, 1, 0 pools) and cannot be tested at all ages.
5. Body types (45): adult fat body, adult oenocyte, adult tracheal cell, hemocyte, indirect flight muscle, intestinal stem cell, enteroblast, enteroendocrine cell, muscle cell, germline cell, follicle cell, and others. Best powered body types with pools per age (30, 50, 70): adult fat body 12, 12, 12; adult oenocyte 12, 12, 12; enteroblast 12, 11, 12; hemocyte of body 12, 11, 12; intestinal stem cell 12, 11, 7; adult tracheal cell 11, 12, 12; muscle cell 11, 12, 12; crop 12, 11, 12. Several body types have zero pools at 50 or 70 days (for example enterocyte of anterior adult midgut epithelium 2, 0, 0 and gustatory receptor neuron 6, 0, 0).
6. The 5 day FCA arm: the same released files contain 5 day cells, so one file holds both 5 day and 30 day flies. But the 5 day cells come from the earlier Fly Cell Atlas study, with different sample preparation, and the 5 day arm includes mixed sex pools (4,007 head cells and 4,345 body cells labeled mix), while AFCA pools are single sex. A 5 day versus 30 day contrast would compare study, preparation, and sex mixing as well as age.
7. Post-mitotic versus dividing: adult fly brain neurons are post-mitotic. Gut intestinal stem cells, enteroblasts, germline cells, and follicle cells divide. The post-mitotic brain neurons are the headline types for hyperfunction theory in fly.
8. Data form: the released matrices are log1p normalized to 10,000 counts per cell. Log1p means the natural log of one plus the value. Raw counts are not stored; applying expm1 (exponential minus one) recovers expression proportions up to a common scale.
9. Fly mTORC1 ortholog mapping now exists as results/mtor-diopt-raw-v9.1.json (191 of 200 genes, see section 3, point 5). Presence of the mapped fly symbols in the AFCA count matrix is still NOT VERIFIED.
10. Verdict: PRIMARY for the mature to old test (30, 50, 70 days) in the well powered head neuron and glia types and body types listed in points 4 and 5, with pool as the unit and sex as a covariate. The 5 day FCA versus 30 day AFCA young versus mature arm is EXPLORATORY ONLY because age and study are perfectly confounded.

## 16. Human GTEx v8 bulk

Source files read: results/followup-gtex-v8-summary.json, results/followup-gtex-v8-tissue-audit.csv, data/manifest/gtex_v8.json, reports/followup-gtex-v8-open-portal.md.

1. Design: bulk RNA sequencing of postmortem human tissues. Bulk means RNA from a whole tissue piece, mixing all cell types together, with no per cell resolution.
2. Scale: 17,382 samples, 56,200 genes, 47 primary tissues plus 2 isolated cell lines. Age is given in decade bins from 20 to 29 through 70 to 79. Example tissue sample counts: Adipose Subcutaneous 663, Artery Tibial 663, Adipose Visceral 541, Breast Mammary Tissue 459, Brain Cortex 255, Brain Cerebellum 241, Whole Blood (in track 2), Muscle Skeletal (in track 2), Lung (in track 2), Kidney Cortex (in track 2), Ovary (in track 2), Testis (in track 2). Five tissues were excluded for having fewer than 50 donors.
3. Data location: the count matrix GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz (917 megabytes) is present OUTSIDE the repo at /home/reza/projects/agescape-revision-data/gtex/. The repo manifest data/manifest/gtex_v8.json records downloaded as false because the file lives outside the repo tree; the followup report confirms the full count gate was run across the matrix (56,200 genes by 17,382 samples, 515,414,926 nonzero entries). Metadata are under /home/reza/projects/agescape-revision-data/gtex-metadata/.
4. Exclusion reason, CONFIRMED: a bulk signature score cannot separate a cell intrinsic rise in mTORC1 activity from a shift in cell fractions. Cell fraction means the share of each cell type in the tissue. If old tissue has more fibroblasts and fibroblasts express mTORC1 genes highly, the bulk score rises even if no single cell changes. The test requires per cell type scores, which bulk data cannot give.
5. Verdict: EXCLUDED as a primary, secondary, or exploratory test of the per cell type mTORC1 trajectory. Usable only as a descriptive bulk level sanity check, with the cell fraction confound stated every time it is cited.

## 17. Every other dataset in the repo

### 17.1 Perez blood (Human Cell Atlas census, single cell)

Source file: results/followup-hcata-perez-donors.csv (99 donors).

1. Donors: 99, ages 21 to 75 years. Bins: 72 young (20 to 39), 14 mature (40 to 59), 13 old (60 plus). Total cells 486,418.
2. Sex: 97 female and 2 male overall. Per bin: young 71 female and 1 male, mature 14 female and 1 male, old 12 female and 0 male. The dataset is effectively female only. Processing cohorts 1 to 4 are mixed, with cohort 4 holding 41 donors.
3. Cell type breakdown per bin was not computed in this pass; the donor file is donor level only.
4. Verdict: SECONDARY with a strong sex caveat. All three bins meet the 6 donor rule, but the result would be a female only result and cannot be adjusted for sex. Do not pool with Yazar without a sex by dataset check.

### 17.2 Guilliams liver (Human Cell Atlas census, single cell)

Source file: results/followup-hcata-guilliams-donors.csv (10 donors).

1. Donors: 10, ages 28 to 77 years. Bins: 1 young, 4 mature, 5 old. Sex: 8 female and 2 male. Total cells 81,609. Donors carry reported diseases (for example hepatocellular adenoma, a benign liver tumor) and varied diets.
2. Verdict: EXCLUDED. Reason: no bin reaches 6 donors, and donors are not healthy controls.

### 17.3 HRCA retina (Human Retina Cell Atlas, single cell, multi study)

Source files: results/followup-organ-10-eye-hrca-donors.csv (476 rows, 108 donors), results/followup-organ-10-eye-hrca-donor-audit.csv, results/followup-organ-10-eye-hrca-fractions.csv.

1. Donors: 108 with exact ages 3 to 90 years. Bins: 8 under 20, 9 young (20 to 39), 15 mature (40 to 59), 76 old (60 plus). Studies: Chen ancestry, Shekhar GSE237204, Chen GSE226108, Chen GSE247157, Hafler GSE137537, Scheetz GSE130636, Wong E-MTAB-7316, and Roska EGAS00001004561 (the Roska donors have non exact ages of 50 to 80 years and were excluded from the exact age analysis).
2. Cell types: 10 types (AC amacrine cell, Astrocyte, BC bipolar cell, Cone, HC horizontal cell, MG Muller glia, Microglia, RGC retinal ganglion cell, RPE retinal pigment epithelium, Rod). Donor presence in the Sn_Adult_MacularOnly analysis (86 donors): BC 85, AC 86, RGC 86, Rod not shown here but present in the fractions file, Cone and others present in most donors, RPE present in only 15 of 86 donors. Per cell type per age bin donor counts were not computed from the available files and must be checked before scoring RPE or any rare type.
3. Post-mitotic versus dividing: photoreceptors (Rod, Cone), bipolar cells, amacrine cells, horizontal cells, and retinal ganglion cells are post-mitotic. Muller glia, astrocytes, microglia, and RPE divide or can re-enter division. The post-mitotic photoreceptors are the headline types.
4. Confounds: study is a covariate (7 studies plus Roska), and retinal region (macular versus peripheral) varies by donor.
5. Verdict: SECONDARY. Reasons: young bin has 9 donors (meets the rule) and old bin has 76, but the study mix and the thin young bin limit power, and per cell type per bin counts are unverified. Do not score RPE without the presence check.

### 17.4 PBMC GSE213516 and GSE214546 (human blood, single cell)

Source files: results/followup-mature-pbmc-donor-counts.csv, results/followup-mature-pbmc-GSE213516-hellinger-donors.csv, results/followup-mature-pbmc-GSE214546-hellinger-donors.csv.

1. GSE213516: 10 donors, 3 mature (ages 30, 36, 36) and 7 old (ages 60, 60, 65, 66, 66, 74, 77). No young bin.
2. GSE214546: 20 donors, 11 mature (ages 30, 30, 31, 31, 31, 32, 32, 32, 34, 35, 35) and 9 old (ages 60, 60, 61, 61, 62, 62, 62, 63, 63). No young bin. CMV (cytomegalovirus, a common chronic virus) status is recorded per donor and is a covariate for blood.
3. Verdict: EXPLORATORY for a mature versus old contrast only. Reasons: no young bin exists in either cohort, and GSE213516 has only 3 mature donors. The repo already labels both as testable at cohort level for mature versus old with cell type floors still applying.

### 17.5 Lake kidney (human kidney, single cell and single nucleus)

Source files: results/followup-lake-kidney-composition-donor-counts.csv, results/followup-lake-kidney-hellinger-donors.csv, results/followup-lake-kidney-p1-donor-scores.csv.

1. Donors: 28, ages 30 to 66 plus 1 donor under 20. Bins: 7 young (20 to 39), 15 mature (40 to 59), 5 old (60 plus), 1 under 20. Two assay releases: scCv3 (single cell version 3, 18 donors) and snCv3 (single nucleus version 3, 10 donors). Assay must be a covariate.
2. Cell types: 26 types. Donors with at least 20 cells per bin (young, mature, old): endothelial cell 7, 15, 5; epithelial cell of proximal tubule 7, 15, 5; kidney loop of Henle thick ascending limb epithelial cell 7, 15, 5; kidney collecting duct principal cell 7, 14, 5; kidney collecting duct intercalated cell 7, 12, 4; kidney connecting tubule epithelial cell 7, 8, 4; T cell 3, 6, 5; podocyte 2, 1, 4. Most types meet the young and mature bins; the old bin is 5 donors, just below the rule.
3. Verdict: SECONDARY. Reason: the old bin has 5 donors, one below the 6 donor rule, so the old contrast is underpowered. The young and mature bins are usable.

### 17.6 Cui testis (human testis, single cell, GEO GSE254315)

Source files: results/followup-cui-testis-donor-map.csv, results/followup-cui-testis-qc.csv.

1. Donors: 25 included in the inferential count, ages 30 to 69 years. Bins: 4 young (20 to 39), 18 mature (40 to 59), 3 old (60 plus). Three donors from an external atlas were reused and excluded. One donor has an age discrepancy (primary age 40 versus GEO age 39).
2. Verdict: EXPLORATORY. Reasons: young bin has 4 donors and old bin has 3 donors, both below the rule. Male only by tissue. Usable only for a descriptive mature trajectory.

### 17.7 Naked mole rat spleen (GSE214390, single cell, anti CD3 sorted)

Source file: results/followup-nmr-spleen-t-gse214390-donors.csv. Report: reports/followup-nmr-spleen-t-gse214390.md.

1. Animals: 7, all non breeding virgin males. Young: 3 animals aged 2 years. Old: 4 animals aged 24 years. No mature bin.
2. Confounds: breeding colony separates young and old with zero overlap (young from colonies MS 60, MS 74, MS 61; old from colonies 5000 and 25). Colony effects cannot be separated from age. Libraries are anti CD3 FACS sorted splenocytes (about 97 to 99 percent T and ILC lineages), not whole spleen. ILC means innate lymphoid cell.
3. Verdict: EXCLUDED as a primary test. Reasons: 3 versus 4 animals is below the rule, colony is perfectly confounded with age, and the sort restricts the cell types to T and ILC lineages. Descriptive only.

### 17.8 Naked mole rat skin (GSE152886, single cell)

Source files: data/manifest/GSE152886_nmr_skin_raw.json, results/m6-nmr-de-young-vs-aged.csv, results/nmr-skin-cluster-annotation.csv.

1. The raw file was downloaded 2026-10-14 (28 megabytes). A young versus aged differential expression file exists in results, and a cluster annotation file exists. Donor counts per age and the young and old ages were NOT re-verified in this pass.
2. Verdict: EXPLORATORY, pending verification of donor counts and ages. The naked mole rat gene mapping file data/reference/nmr-ensg2symbol.tsv exists, but mTORC1 coverage for naked mole rat was not checked.

### 17.9 Zebrafish testis (GEO GSE275361, single cell)

Source files: results/extended-zebrafish-vector-donors.csv, results/extended-zebrafish-vector-donors-broad.csv, notes/extended-dataset-inventory.md.

1. Animals: 10 individual male fish at 5, 12, 20, 22, and 27 months. Fish per age: 2 at 5 months, 2 at 12 months, 1 at 20 months, 1 at 22 months, 4 at 27 months. All male. The fine grained germ cell stage analysis uses 6 fish (5 to 22 month object).
2. Compartments: 3 broad groups (germ cells, immune cells, blood plus other somatic cells). Broad germ cell displacement can reflect changed germ cell stage composition, not a cell intrinsic effect.
3. Verdict: EXCLUDED as a primary test. Reasons: 1 to 4 fish per age is below the rule, and the 27 month group has incomplete spermatogenesis as a separate covariate. Descriptive only.

### 17.10 Muscle Perez (human skeletal muscle, single nucleus, GEO GSE167186)

Source file: results/followup-muscle-perez-donor-summary.csv. Manifest: data/manifest/GSE167186.json.

1. Donors: 17. Young: 6 donors aged 19, 20, 21, 21, 21, 22. Old: 11 donors aged 70, 72, 72, 75, 75, 75, 76, 79, 79, 82, 90. No mature bin. Nuclei per donor range 4,206 to 11,512.
2. Cell type breakdown per donor was not verified in this pass.
3. Verdict: SECONDARY for a young versus old contrast only. Reasons: young bin meets the rule with exactly 6 donors, old bin has 11, but there is no mature bin so no trajectory can be drawn.

### 17.11 Ovary Jin (human ovary, single nucleus)

Source files: results/followup-ovary-jin-celltype-donor-counts.csv, results/followup-ovary-jin-donor-qc.csv.

1. Donors: 8. Young: 4 donors aged 23, 27, 28, 29. Reproductively aged: 4 donors aged 47 or 49, 51, 52, 54. One donor has an age conflict: GEO and snATAC say 49, snRNA metadata says 47. snATAC means single nucleus assay for transposase accessible chromatin, a method that measures open DNA regions.
2. Cell types: 8 types (BEC blood endothelial cell, EpiC epithelial cell, GC granulosa cell, IC immune cell, LEC lymphatic endothelial cell, SC stromal cell, SMC smooth muscle cell, TC theca cell).
3. Verdict: EXPLORATORY. Reason: 4 versus 4 donors is below the rule. Female only by tissue.

### 17.12 Ovary postmenopausal (human ovary, single cell)

Source file: results/followup-ovary-postmenopausal-celltype-donor-counts.csv.

1. Donors: 28, ages 50 to 84 years only. No young bin and no mature bin below 50.
2. Verdict: EXCLUDED. Reason: no young bin exists, so no young to old trajectory can be tested.

### 17.13 De Man lung (human lung, single cell, IPF atlas)

Source files: results/followup-de-man-eligibility-summary.csv, results/followup-de-man-donor-crosswalk.csv, data/manifest/de_man_sources.json.

1. Two sources. Baylor: 32 subjects, ages 11 to 72 years, bins 9 young, 13 mature, 7 old, 3 under 20. But the Baylor raw matrices were downloaded without cell annotations, and no integrated object exists, so the Baylor arm is unusable as is.
2. IPF Cell Atlas: 28 subjects, ages 20 to 80 years, bins 12 young, 7 mature, 9 old, with released control annotations. IPF means idiopathic pulmonary fibrosis, a scarring lung disease. Whether the 28 subjects are all controls or a mix of IPF patients and controls was NOT verified in this pass.
3. Verdict: EXPLORATORY. Reasons: the Baylor arm lacks annotations, and the disease versus control split in the IPF atlas arm is unverified. Do not use until the control status of each subject is confirmed.

### 17.14 Jia heart (human heart, single nucleus, Science Advances 2026)

Source file: reports/followup-jia-heart.md, data/manifest/jia_heart.json.

1. Status: metadata gate only. No expression matrix was downloaded or read. The human data are public on Figshare (DOI 10.6084/m9.figshare.31939227, 44 matrices), but acquisition was not authorized in this repo.
2. The gate report marks adult exact age analysis as BLOCKED: only 6 internal postnatal snRNA donors have exact ages, 5 AG6 donors have 5 year bands, and study source is completely confounded with the old group (AG4 and AG5 are all internal, AG6 is entirely external). Only 6 versus 5 donors are available before cell type exclusions.
3. Verdict: EXCLUDED because the data are not acquired and the design is blocked as confirmatory evidence. Revisit only if the expression matrices are acquired and the 6 versus 5 donor limit is accepted as exploratory.

### 17.15 Kedlian muscle (human skeletal muscle, single nucleus, E-MTAB-13874)

Source file: results/followup-kedlian-resume-attempt.json.

1. Status: download is 5.3 percent complete (212 megabytes of 4,025 megabytes) and did not finish. The file is not present for analysis.
2. Verdict: EXCLUDED because the data are not acquired.

### 17.16 Tabula Sapiens 2 blood (TS2, single cell)

Source files: results/followup-ts2-donor-summary.csv, results/followup-ts2-blood-nk-donor-summary.csv, data/manifest/tabula_sapiens_2_0_blood.json.

1. Donors: 24, ages 22 to 74 years. Bins: 7 young (20 to 39), 11 mature (40 to 59), 4 old (60 plus), 0 under 20. Sex: 12 female and 10 male (2 donors without recorded sex in the summary file).
2. The analyzed natural killer subset has 7 donors (ages 33, 45, 59, 59, 60, 61, 69). No young bin exists for that subset.
3. Verdict: EXPLORATORY. Reason: the old bin has 4 donors, below the rule. The blood H5AD file is present outside the repo at ../agescape-revision-data/ts2/blood.h5ad (2.6 gigabytes).

### 17.17 M9 lung and kidney cohorts (CELLxGENE Census, single cell)

Source file: results/m9-donor-cell-counts-prethreshold.csv.

1. Lung Integrated: 139 donors, ages 2 to 81 years. Bins: 50 young, 40 mature, 29 old, 20 under 20. Cell types: 50. Verdict: SECONDARY. All three bins meet the rule.
2. Lung CellRef: 21 donors, ages 12 to 76 years. Bins: 6 young, 7 mature, 4 old, 4 under 20. Cell types: 46. Verdict: EXPLORATORY (old bin 4).
3. ImmuneAging BAL (bronchoalveolar lavage, fluid washed from the lung): 12 donors, ages 20 to 75 years. Bins: 5 young, 2 mature, 5 old. Cell types: 31. Verdict: EXPLORATORY (mature bin 2).
4. Kidney LivingDonor: 19 donors, ages 33 to 65 years. Bins: 6 young, 10 mature, 3 old. Cell types: 17. Verdict: EXPLORATORY (old bin 3).
5. Kidney NormalAdult: 18 donors, ages 43 to 74 years. Bins: 0 young, 7 mature, 11 old. Cell types: 28. Verdict: EXPLORATORY (no young bin).
6. Kidney SCR v15: 18 donors, ages 30 to 66 years. Bins: 6 young, 11 mature, 1 old. Cell types: 25. Verdict: EXPLORATORY (old bin 1).
7. Kidney SN v15: 10 donors, ages 14 to 76 years. Bins: 1 young, 4 mature, 4 old, 1 under 20. Cell types: 26. Verdict: EXCLUDED (no bin reaches 6).

### 17.18 Organ followup datasets 01 to 17 (small human cohorts)

1. Organ 01 skin sole, Sole-Boldo GSE130973, single cell: 5 donors, ages 25 to 70 years, bins 2 young, 1 mature, 2 old. Verdict: EXPLORATORY (5 donors total). Source: results/followup-organ-01-skin-sole-boldo-gse130973-donors.csv.
2. Organ 02 skin fibroblasts, GSE307377, bulk RNA sequencing of cultured primary dermal fibroblasts: 9 donors, ages 23 to 72 years, bins 4 young, 0 mature, 5 old. Verdict: EXCLUDED (bulk assay, and no mature bin). Source: results/followup-organ-02-skin-fibroblasts-gse307377-donors.csv and reports/followup-organ-02-skin-fibroblasts-gse307377.md.
3. Organ 03 skin Zou, HRA000395: no donor file was found in results. The script scripts/run_followup_organ_03_skin_zou_blocker.py exists. Verdict: EXCLUDED (not present in usable form; status not verified).
4. Organ 04 pancreas, Enge GSE81547, single cell: 8 donors, ages 1 to 54 years, bins 3 under 20, 3 young, 2 mature, 0 old. Verdict: EXCLUDED (no old bin; 3 donors are children).
5. Organ 05 bone marrow, Adelman GSE104406, bulk RNA sequencing of FACS sorted hematopoietic stem cell enriched cells: 20 donors, 10 young (ages 18 to 28, one age imputed as under 30) and 10 old (ages 65 to 75). No mature bin. Verdict: EXCLUDED (bulk assay; usable only as a bulk young versus old check).
6. Organ 06 bone marrow HSC, GSE302126, single cell: 70 donors, ages 19 to 87 years, bins 24 young, 15 mature, 30 old, 1 under 20. Verdict: SECONDARY. All three bins meet the rule. Note: HSC means hematopoietic stem cell, the blood forming stem cell. Cell type breakdown per bin was not verified in this pass and must be checked before scoring, because the donor file is donor level.
7. Organ 07 eye Yan, GSE148077, single cell retina: 7 donors, ages 53 to 78 years, bins 0 young, 1 mature, 6 old. Verdict: EXCLUDED (no young bin).
8. Organ 08 eye RPE, GSE159435, bulk RNA sequencing: 13 donors, ages 31 to 93 years, bins 1 young, 2 mature, 10 old. RPE means retinal pigment epithelium. Verdict: EXCLUDED (bulk assay, and young bin 1).
9. Organ 09 eye, HRA014708, single cell retina: 12 donors per Table 1 (13 per Figshare description), ages 34 to 92 years, bins 2 young, 4 mature, 6 old. Raw reads are controlled access (GSA-Human, not applied for); the analysis used 18 open Figshare count matrices. One donor (D2, age 55) has a sex mismatch between Table 1 (male) and expression sex (female by XIST and Y chromosome genes). Verdict: EXPLORATORY (young bin 2; partial access block). Sources: results/followup-organ-09-eye-hra014708-donors.csv, reports/followup-organ-09-eye-hra014708-BLOCKED.md.
10. Organ 10 eye HRCA: see section 17.3.
11. Organ 11: no organ 11 dataset was found in results or scripts. Verdict: not present.
12. Organ 12 adipose, Zhou HRA001279, single nucleus: 14 donors, ages 16 to 87 years, bins 6 young, 0 mature, 7 old, 1 under 20. Verdict: EXPLORATORY (no mature bin). Source: results/followup-organ-12-adipose-zhou-hra001279-donors.csv.
13. Organ 13, 14, 15: no datasets numbered 13, 14, or 15 were found in results or scripts. Verdict: not present.
14. Organ 16 heart Kanemaru, Heart Cell Atlas: 25 donors, ages given as 5 year brackets only (20 to 25 through 70 to 75). Diagnoses are stroke, intracerebral haemorrhage, trauma, suicide, and brain injury, so donors are not healthy controls. Sex: 14 female and 11 male. Verdict: EXPLORATORY (bracketed ages only, disease diagnoses, exact age bins cannot be built). Source: results/followup-organ-16-heart-kanemaru-donors.csv.
15. Organ 17 heart Gao: see section 6.

### 17.19 Methylation cohorts, AnAge, rat, cynomolgus, macaque

1. Methylation cohorts: 1,000 methylation array profiles (results/analysis-cohort-summary.csv). Methylation arrays measure DNA methylation (chemical marks on DNA), not gene expression. An mTORC1 expression score cannot be computed from them. Verdict: EXCLUDED (wrong data type).
2. AnAge: a species maximum lifespan metadata table (data/manifest/anage_dataset.json). No expression data. Verdict: EXCLUDED.
3. Rat multi tissue aging and caloric restriction, GEO GSE137869: one library per tissue, sex, and condition, so no biological replication exists for an animal level test. Verdict: EXCLUDED. Source: notes/extended-dataset-inventory.md.
4. Cynomolgus cardiopulmonary atlas: accessions CRA002577 (lung) and CRA002689 (heart) are known, but count matrices and per animal metadata have not been ingested. Verdict: EXCLUDED (not present). Source: notes/extended-dataset-inventory.md.
5. Rhesus macaque brain lifespan preprint: 55 animals and 5.3 million nuclei reported, but no usable accession has been verified. Verdict: EXCLUDED (not present). Source: notes/extended-dataset-inventory.md.
6. TMS FACS Brain Non-Myeloid: see section 5, point 2. The file is absent from the repo data directories. Verdict: EXCLUDED (not present).

## 18. Claim verification log (claims from the task brief, rechecked from files)

1. TMS has no mouse brain in our data: CONFIRMED for data present. One FACS brain file was downloaded 2026-10-11 per its manifest but is absent from data/raw and data/interim now.
2. TMS heart cardiomyocytes have only 5 donors (1 young, 3 mature, 1 old): CONFIRMED under a 20 cell per donor filter with mature defined as 18 to 24 months. Without the filter the counts are 1 young at 3 months, 2 mature at 18 months, 2 old at 30 months, plus 2 at 24 months.
3. Gao heart has 117 donors (20 young, 53 mature, 44 old): CONFIRMED exactly.
4. Gao heart has 109 donors with at least 20 cells: CORRECTED. The full cohort has 115 cardiomyocyte donors with at least 20 cells (20 young, 53 mature, 42 old). The number 109 is the cardiomyocyte donor count in the mature only file (age 30 and above), of which 107 have at least 20 cells.
5. HBCC has 24 donors aged 20 to 29 of 88 total, 64 mature: CONFIRMED with definitions stated. Total including children is 134. The number 88 is adults aged 20 and above. The number 64 is donors aged 30 and above.
6. MSSM has 4 donors aged 20 to 30 of 213 total: CONFIRMED for the 20 to 29 slice (exactly 4 donors). The total is 214 in the prethreshold file, 213 in the cell fraction file, and 212 in the expression vector file.
7. SEA-AD has about 1 donor under 30: CONFIRMED (exactly 1 donor, age 29).
8. RADC has ages 64 to 89 only: CONFIRMED (18 donors, all old).
9. PsychAD has 284 control donors, 27 cell types, 83 under 30: PARTLY CORRECTED. The file holds 284 donors and 27 cell type assays, and 83 donors are under 30, but only 251 donors carry the Control flag value 1. Control only test bins are 48 young, 73 mature, 77 old.
10. PsychAD pseudobulk is present on Beast: CONFIRMED. The file data/external/dlpfc-atlas/lifespan_pseudobulk.rds is present. No Synapse pull is needed. Access is controlled under the AD Knowledge Portal DUA.
11. mTORC1 genes are present in PsychAD: CONFIRMED with a limit. 192 of 200 genes are present. Missing 8 are listed in section 3, point 2.
12. Worm Gao covers days 1, 6, and 14: CONFIRMED, with day 12 also present and omitted from the brief. Platform is confounded with age: CONFIRMED (day 1 is all NovaSeq 6000; days 6, 12, and 14 are mixed NextSeq 2000 and NovaSeq 6000).
13. Fly AFCA has ages 30, 50, and 70 only and 5 day cells are FCA: CONFIRMED, with the correction that the 5 day FCA cells sit in the same released files as the AFCA cells, separated by the dataset column. Age and study are perfectly confounded for a 5 day versus 30 day contrast.
14. GTEx exclusion reason (cell fraction shifts confound a bulk signature score): CONFIRMED as the reason. The matrix is present outside the repo, so exclusion is by design, not by missing data.
15. All male 30 month TMS confound: CONFIRMED and extended. Ages 1, 24, and 30 months are all male, and 21 months is all female. Only 3 and 18 months are mixed sex.

## 19. Blockers and open items for Phase 2

1. PsychAD control definition: resolve the 33 donors with Control flag value 0 before the test. The M10 analysis used all 284 donors; the test plan says control donors. Decide whether to use 251 controls or 284 donors, and document the choice.
2. PsychAD EN_L5_ET assay: only 131 of 284 donors have any counts. Check per age bin presence before scoring this type, or drop it.
3. Mouse ortholog table gaps: 16 human mTORC1 genes have no row in data/reference/orthologs-mouse-human.csv, including GAPDH, ENO1, and G6PD, which have known mouse orthologs. Repair the table before mouse scoring, or the mouse score will silently use 184 genes.
4. Worm and fly ortholog mapping: a DIOPT version 9.1 mapping now exists as untracked results/mtor-diopt-raw-v9.1.json (fly 191 of 200, worm 187 of 200). Report presence of the mapped symbols in the AFCA and worm count matrices before scoring.
5. Yazar donor identifier: confirm that one donor_id value equals one person. The identifiers look like paired numbers (for example 1000_1001). If each identifier is a pool of two people, the unit and the donor counts change.
6. Gao ambient RNA: the ENCODE v4 study contributes the largest share in every bin and has documented cardiomyocyte ambient RNA contamination in other nuclei. The mTORC1 score must be checked with and without ENCODE, and with the ambient fraction as a covariate.
7. TMS: no tissue meets the 6 donor rule, and sex is confounded with age. TMS can only be exploratory. Do not present any TMS result as a primary mouse verdict.
8. HBCC, MSSM, and PsychAD overlap: the three brain cohorts share donors. Count PsychAD once as the primary brain test. HBCC and MSSM are cross checks, not independent replications.
9. NMR skin donor counts and ages were not re-verified in this pass. Verify before any use.
10. Organ 06 bone marrow HSC cell type breakdown per bin was not verified in this pass. Verify before scoring.
11. De Man IPF atlas disease versus control split was not verified. Verify before any use.
12. HRCA per cell type per age bin donor counts were not computed from the available files. Verify before scoring RPE or any rare retinal type.
13. Gao and Yazar mTORC1 gene presence in the count matrices was not rechecked in this pass. Check the exact present count (expected near 200 of 200 for human data) before scoring.

## 20. MSigDB Hallmark mTORC1 signaling gene list (200 genes, M5924)

Source: MSigDB gene set page for HALLMARK_MTORC1_SIGNALING, read 2026-11-29. The list is: ABCF2, ACACA, ACLY, ACSL3, ACTR2, ACTR3, ADD3, ADIPOR2, AK4, ALDOA, ARPC5L, ASNS, ATP2A2, ATP5MC1, ATP6V1D, AURKA, BCAT1, BHLHE40, BTG2, BUB1, CACYBP, CALR, CANX, CCNF, CCNG1, CCT6A, CD9, CDC25A, CDKN1A, CFP, COPS5, CORO1A, CTH, CTSC, CXCR4, CYB5B, CYP51A1, DAPP1, DDIT3, DDIT4, DDX39A, DHCR24, DHCR7, DHFR, EBP, EDEM1, EEF1E1, EGLN3, EIF2S2, ELOVL5, ELOVL6, ENO1, EPRS1, ERO1A, ETF1, FADS1, FADS2, FDXR, FGL2, FKBP2, G6PD, GAPDH, GBE1, GCLC, GGA2, GLA, GLRX, GMPS, GOT1, GPI, GSK3B, GSR, GTF2H1, HK2, HMBS, HMGCR, HMGCS1, HPRT1, HSP90B1, HSPA4, HSPA5, HSPA9, HSPD1, HSPE1, IDH1, IDI1, IFI30, IFRD1, IGFBP5, IMMT, INSIG1, ITGB2, LDHA, LDLR, LGMN, LTA4H, M6PR, MAP2K3, MCM2, MCM4, ME1, MLLT11, MTHFD2, MTHFD2L, NAMPT, NFIL3, NFKBIB, NFYC, NHERF1, NIBAN1, NMT1, NUFIP1, NUP205, NUPR1, P4HA1, PDAP1, PDK1, PFKL, PGK1, PGM1, PHGDH, PIK3R3, PITPNB, PLK1, PLOD2, PNO1, PNP, POLR3G, PPA1, PPIA, PPP1R15A, PRDX1, PSAT1, PSMA3, PSMA4, PSMB5, PSMC2, PSMC4, PSMC6, PSMD12, PSMD13, PSMD14, PSME3, PSMG1, PSPH, QDPR, RAB1A, RDH11, RIT1, RPA1, RPN1, RRM2, RRP9, SC5D, SCD, SDF2L1, SEC11A, SERP1, SERPINH1, SHMT2, SKAP2, SLA, SLC1A4, SLC1A5, SLC2A1, SLC2A3, SLC37A4, SLC6A6, SLC7A11, SLC7A5, SORD, SQLE, SQSTM1, SRD5A1, SSR1, STARD4, STC1, STIP1, SYTL2, TBK1, TCEA1, TES, TFRC, TM7SF2, TMEM97, TOMM40, TPI1, TRIB3, TUBA4A, TUBG1, TXNRD1, UBE2D3, UCHL5, UFM1, UNG, USO1, VLDLR, WARS1, XBP1, YKT6.

## 21. Sources read for this inventory

1. Repo state and manifests: git status and log on Beast; data/manifest/tms_droplet_raw.json; data/manifest/tms_facs_brain_nonmyeloid.json; data/manifest/afca_head.json; data/manifest/afca_body.json; data/manifest/worm_gao_integrated.json; data/manifest/worm_roux_atlas.json; data/manifest/gtex_v8.json; data/manifest/jia_heart.json; data/manifest/human_census_2025_11_08_h5ads.json; data/manifest/tabula_sapiens_2_0_blood.json; data/manifest/de_man_sources.json; data/manifest/GSE152886_nmr_skin_raw.json; data/manifest/GSE167186.json; data/manifest/anage_dataset.json.
2. Repo data files read directly: data/raw/tms_droplet_raw.h5ad; data/interim/m1-qc-cleaned-Heart_and_Aorta.h5ad; data/interim/m1-qc-cleaned-Lung.h5ad; data/interim/m1-qc-cleaned-Liver.h5ad; data/raw/afca/afca-head.h5ad; data/raw/afca/afca-body.h5ad; data/external/dlpfc-atlas/lifespan_pseudobulk.rds (R, SingleCellExperiment, 34,890 genes by 284 donors); data/reference/orthologs-mouse-human.csv.
3. Repo result tables aggregated: results/followup-between-subject-gao-donors.csv; results/followup-between-subject-yazar-donors.csv; results/followup-mature-between-subject-gao-donors.csv; results/followup-organ-17-heart-gao-donors.csv; results/m9-donor-cell-counts-prethreshold.csv; results/m9-cohort-summary.csv; results/m10-cohort-summary.csv; results/followup-mature-psychad-m10-cohort-summary.csv; results/m9-m10-donor-overlap-audit.csv; results/reviewer-phase2-human-age-distributions.csv; results/analysis-cohort-summary.csv; results/extended-worm-vector-donors.csv; results/extended-worm-sample-design.csv; results/extended-worm-vector-platform-audit.csv; results/extended-worm-vector-global-platform-audit.csv; results/extended-roux-vector-libraries.csv; results/extended-afca-vector-donors.csv; results/extended-zebrafish-vector-donors.csv; results/followup-gtex-v8-summary.json; results/followup-gtex-v8-tissue-audit.csv; results/followup-hcata-perez-donors.csv; results/followup-hcata-guilliams-donors.csv; results/followup-organ-10-eye-hrca-donors.csv; results/followup-organ-10-eye-hrca-donor-audit.csv; results/followup-organ-10-eye-hrca-fractions.csv; results/followup-mature-pbmc-donor-counts.csv; results/followup-mature-pbmc-GSE213516-hellinger-donors.csv; results/followup-mature-pbmc-GSE214546-hellinger-donors.csv; results/followup-lake-kidney-composition-donor-counts.csv; results/followup-lake-kidney-hellinger-donors.csv; results/followup-nmr-spleen-t-gse214390-donors.csv; results/followup-cui-testis-donor-map.csv; results/followup-muscle-perez-donor-summary.csv; results/followup-ovary-jin-celltype-donor-counts.csv; results/followup-ovary-jin-donor-qc.csv; results/followup-ovary-postmenopausal-celltype-donor-counts.csv; results/followup-de-man-eligibility-summary.csv; results/followup-de-man-donor-crosswalk.csv; results/followup-ts2-donor-summary.csv; results/followup-ts2-blood-nk-donor-summary.csv; results/followup-kedlian-resume-attempt.json; results/followup-organ-01-skin-sole-boldo-gse130973-donors.csv; results/followup-organ-02-skin-fibroblasts-gse307377-donors.csv; results/followup-organ-04-pancreas-enge-gse81547-donors.csv; results/followup-organ-05-bm-adelman-gse104406-donors.csv; results/followup-organ-06-bm-hsc-gse302126-donors.csv; results/followup-organ-07-eye-yan-gse148077-donors.csv; results/followup-organ-08-eye-rpe-gse159435-donors.csv; results/followup-organ-09-eye-hra014708-donors.csv; results/followup-organ-12-adipose-zhou-hra001279-donors.csv; results/followup-organ-16-heart-kanemaru-donors.csv.
4. Repo reports and notes read: report/m9-human-cohorts.md; report/m10-dlpfc-lifespan-atlas.md; report/extended-cross-species-aging.md; reports/followup-11pt-block10-benchmark.md; reports/followup-11pt-block1-residual-dispersion.md; reports/followup-gtex-v8-open-portal.md; reports/followup-jia-heart.md; reports/followup-organ-09-eye-hra014708-BLOCKED.md; reports/followup-organ-01-skin-sole-boldo-gse130973.md; reports/followup-organ-02-skin-fibroblasts-gse307377.md; reports/followup-organ-05-bm-adelman-gse104406.md; reports/followup-nmr-spleen-t-gse214390.md; notes/extended-dataset-inventory.md; notes/extended-analysis-methods.md; notes/adkp-data-use-verification.md; notes/m9-data-scoping.md.
5. External source read: MSigDB HALLMARK_MTORC1_SIGNALING gene set page and gene set download (gsea-msigdb.org), 200 genes, M5924, Liberzon and colleagues 2015.
6. Parallel worker files found during final checks (untracked, not created by this inventory): results/mtor-diopt-raw-v9.1.json (DIOPT version 9.1 fly and worm orthologs for the 200 genes, read 2026-11-29), results/mtor-geneset-HALLMARK_MTORC1_SIGNALING.csv and .gmt (200 genes), results/mtor-prepare-genesets.py.
7. Work scripts used in this inventory (kept in /tmp on Beast, not committed): /tmp/mtor_agg.py, /tmp/mtor_agg2.py, /tmp/mtor_agg3.py, /tmp/mtor_agg4.py, /tmp/mtor_agg5.py, /tmp/mtor_agg6.py, /tmp/mtor_tms.py, /tmp/mtor_tms2.py, /tmp/mtor_tms3.py, /tmp/mtor_tms4.py, /tmp/psychad_inspect.R, /tmp/psychad2.R, /tmp/psychad3.R, /tmp/mtor_genes.txt.
8. Limits of this inventory: no analysis was run and no scores were computed. Counts were recomputed from the files listed above. Where a count could not be verified from an available file, the text says so plainly instead of giving a number.
