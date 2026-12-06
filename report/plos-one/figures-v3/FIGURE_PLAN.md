# Agescape main figures, plan (figures-v3)

Branch: `figures-serif-v2` (from master f5c05b6, Nov 29, 2026; serif restyle
of the five figures built on `figures-main-five`).
Every headline in the abstract now has a figure that shows and explains it.
The insertion into the tex, Google Doc, and deck happens in a follow-up step
after the macrophage-removal job lands; this job builds the figures only.

## Visual system (binding, all five figures)

Okabe-Ito colorblind-safe palette. Blue #0072B2 = falls with age.
Vermilion #D55E00 = rises with age. Green #009E73 = passes or confirms.
Grey #7F7F7F = null or not significant (open marker). Gold #E69F00 =
reference and chance lines only. STIXGeneral throughout (Nov 29, 2026
serif restyle): STIX is the serif designed for scientific publishing,
bundled with matplotlib; no STIX or Times system font is installed on
Beast and no LaTeX is available for usetex, so the matplotlib-bundled
STIX is the scientific serif here (fallbacks: Liberation Serif, DejaVu
Serif). The paper body is LaTeX default Computer Modern; STIX is the
matching journal serif for the figures. Base size 11 pt, panel titles
13 pt bold, figure titles 14 pt bold, tick labels 10 pt, q/p labels
9.5 pt. Generous whitespace between panels and between text and plot
elements; panel labels large and clearly separated; right-edge q/p
labels get 0.15 in of padding instead of sitting flush on the figure
edge. Despine axes. Row pitch is measured, not guessed: Figure 4 at
13.0 in gives 11.2 to 11.5 pt between rows, which clears the 9 to 9.5 pt
row labels; at 10.5 in the pitch was 6.3 to 7.5 pt and the labels overlapped.
95 percent intervals on every slope. Units on every axis. Direct labels,
no clutter. Every figure and caption stands alone: each term is spelled
out at first use in that figure and caption, and only established field
terminology is used (no invented term or abbreviation).

## Checker change (for the insertion step, not this job)

`scripts/check_plos_manuscript.py` line 38:
`assert len(figures) == 3, f"Expected three main figures, found {len(figures)}"`
becomes `== 5`. The comment on line 22 ("Three main figures ...")
becomes "Five main figures". Appendix Figure D1 (transport) and the six
SI figures are unchanged and are not counted as main figures.

---

## Figure 1. Per-cell expression concentrates on fewer genes with age

- File: `report/plos-one/figures-v3/fig1_concentration.pdf` (and .png)
- Size: 7.2 x 10.0 in.
- Plot script: `scripts/build_fig2_concentration.py` (script name keeps the old figure number; it now writes fig1_concentration)
- Results subsection: "Per-cell expression concentrates on fewer genes
  from maturity to old age" (tex line 237; figure tex line 275).
- Source data: `results/followup-mature-fulldepth-gao-cell-drift.csv`,
  `results/followup-mature-fulldepth-gao-spread.csv`,
  `results/followup-mature-fulldepth-gao-ectopic.csv`,
  `results/followup-mature-fulldepth-yazar-cell-drift.csv`,
  `results/followup-mature-fulldepth-yazar-spread.csv`,
  `results/followup-mature-fulldepth-yazar-ectopic.csv` (Panel A; the
  primary stratified-global rows, `model_spec ==
  stratified_global_primary`, in SD units per decade; the script asserts
  each slope and p against `reports/followup-mature-fulldepth.md`);
  `results/followup-mature-mssm-concentration-pooled.csv` and
  `results/followup-mature-mssm-concentration-slopes.csv` (Panel B;
  raw slopes per decade; the script asserts the microglia slopes, p,
  and q against `reports/followup-mature-mssm-concentration.md`).
- Panels: (A) Heart and blood forest, SD change per decade, 6 rows
  (scatter, Shannon entropy, off-program E2, each in Gao et al. heart
  and Yazar et al. blood). Gao Shannon is borderline (p 0.054) and shown open
  and grey. (B) Brain, three stacked mini-panels in raw units (not SD
  units, so they cannot share Panel A's axis): B1 within-cell scatter,
  B2 Shannon entropy, B3 off-program count E2, each pooled brain versus
  microglia. Microglia E2 s3 is null (p 0.090) and shown open and grey.
- The looser off-program count (E1) is reported nowhere and does not
  appear. The pooled brain E2 s1 is the representative pooled row; the
  other pooled depth bands are also null (p 0.36 to 0.48) and are noted
  in the caption.

### Caption (exact text, from the tex)

Within single cells, expression concentrates on fewer genes with age in human heart and blood, but not in brain. (A) Change per decade in standard deviations (SD) for three measures in Gao et al. heart and Yazar et al. blood, in donors aged 30 years and older. Scatter is the spread of single-cell expression profiles within a cell type, measured as Hellinger distance, a distance between two expression profiles that is 0 when the profiles share the same gene shares and 1 when they share no genes. Shannon entropy is a per-cell measure of how spread out a cell's expression is across genes. Young-silent ectopic count is the count of genes a cell expresses that are silent in young cells of its own type (E2, the young-silent ectopic count; the cross-lineage marker leakage count is not plotted here). Method: slopes are fit per donor by cell type on partial residuals after removing sex, batch, and depth, and values are standardized within cell type. All three measures fall in heart and blood: Gao scatter minus 0.072 SD per decade (p 0.041, 105 donors), Yazar scatter minus 0.020 (p 6.7e-05, 925 donors), Yazar Shannon entropy minus 0.030 (p 0.0036, 925 donors), Gao young-silent ectopic count minus 0.127 (p 0.031, 103 donors), and Yazar young-silent ectopic count minus 0.033 (p 0.0031, 919 donors). Gao Shannon entropy is borderline at minus 0.100 (p 0.054, 105 donors) and is shown open. Selected mature donors are 109 in heart and 932 in blood; fitted donor counts are lower (105 and 925 for scatter and Shannon entropy, 103 and 919 for the young-silent ectopic count) because some selected donors lack eligible cells. The full-range Yazar total is 981 donors. Panel A rows carry no false-discovery-rate-adjusted p value (q), because the correction rule applies per endpoint, not to a family of endpoints. (B) Brain: Mount Sinai School of Medicine (MSSM) brain samples, 209 donors aged 30 years and older, 21 cell types. Pooled brain rows show no overall change: pooled scatter p 0.53, pooled Shannon entropy p 0.46, and pooled young-silent ectopic count in depth band s1 p 0.961 (grey, open). Microglia go the other way: within-cell scatter rises by 0.001707 raw units per decade (p 6.4e-05, q 0.0012, 196 donors, 36,721 cells) and the young-silent ectopic count rises in two depth bands, s1 by 1.264 genes per decade (p 0.011, q 0.021, 117 donors) and s2 by 1.181 genes per decade (p 0.010, q 0.041, 171 donors). Slopes here are raw units per decade, not SD units, so panels A and B are on different scales. Depth bands are by molecules per cell: s1, 1,500 to 2,500; s2, 2,500 to 4,500; s3, 4,500 to 9,000; s4, 9,000 to 18,000. The pooled young-silent ectopic count is null in the three unplotted bands s2 to s4 only (p 0.36 to 0.48); the plotted pooled band s1 has p 0.961 and is not in that range. Conclusion: within-cell expression concentrates in heart and blood, shows no overall change in brain, and microglia alone move the other way in this exploratory single-cohort brain analysis.

---

## Figure 2. How agreement changes as the comparison widens: a four-level hierarchy

- File: `report/plos-one/figures-v3/fig2_hierarchy.pdf` (and .png)
- Size: 7.2 x 8.5 in.
- Plot script: `scripts/build_fig3_hierarchy.py` (script name keeps the old figure number; it now writes fig2_hierarchy)
- Results subsection: "How agreement changes as the comparison widens: a four-level hierarchy" (tex line 305; figure tex line 320).
- Source data: `results/followup-mature-hierarchy-level0.csv` (Panel A;
  the script aggregates per species and asserts the top-unit
  concentration shares against the tex: mouse 96.0 percent in 3
  limb-muscle units, human 49.7 percent in 3 Mount Sinai brain units,
  worm 98.4 percent in embryonic and germline cells);
  `results/followup-mature-concordance-figure-data.csv` (Panels B and C,
  mouse within-tissue and cross-tissue, human within-cohort);
  `results/followup-mature-hierarchy-level2.csv` (Panel C, human
  cross-cohort and fly head-versus-body; Panel B worm, single stratum);
  `reports/followup-mature-concordance-hierarchy.md`, lines 111 to 113
  and 186 to 191 (fly Level 1 and all Level 3 numbers, which are not in
  the CSVs; hard-coded in the script with that citation).
- Panels: (A) Level 0, share of units with at least one significant gene
  (mouse 13 of 59, human 35 of 127, fly 87 of 99, worm 5 of 10). (B)
  Level 1, observed versus null correlation within one tissue or cohort.
  (C) Level 2, observed versus null across tissues or cohorts of one
  species (mouse, human, fly). (D) Level 3, gene sign agreement 0.391
  versus 0.5 chance and function agreement 19.7 percent versus 38.6
  percent expected, with the formal verdicts (0 agree, 1 disagree,
  1,422 unclear).
- Note: the worm cell types in the level0 file are the atlas labels
  verbatim, including the typo `Embroynic_cells`; the figure and caption
  use plain English ("embryonic and germline cells").

### Caption (exact text, from the tex)

How agreement changes as the comparison widens: a four-level hierarchy. A unit is one cell type in one tissue or cohort, one separate test. Method: per-gene age slopes are compared between cell types, tissues, cohorts, or species, and each observed mean correlation is tested against a donor-permutation null, which assigns one permuted age to each donor and shares it across all of that donor's cell types, so it permutes ages, not genes. (A) Level 0, single cell types. Share of units with at least one gene changing with age at a false-discovery-rate-adjusted p value (q) below 0.05 from the Benjamini-Hochberg (BH) correction. Mouse: 13 of 59 units pass, 2,884 significant genes, and 2,769 of those, 96.0 percent, sit in three limb-muscle units (mesenchymal stem cells 1,916 genes, endothelial cells 642, macrophages 211). Human: 35 of 127 units pass, 8,771 genes, and 4,358 of those, 49.7 percent, sit in three Mount Sinai School of Medicine (MSSM) brain units (L2/3 intratelencephalic projecting glutamatergic neurons 1,676 genes, L2/3-6 intratelencephalic projecting glutamatergic neurons 1,551, microglial cells 1,131). Fly: 87 of 99 units pass, 30,418 genes, median 141.5 genes per unit, so the signal is broad only in fly. Worm (Caenorhabditis elegans, C. elegans): 5 of 10 units pass, 2,868 genes, and 2,821 of those, 98.4 percent, sit in embryonic cells (2,358 genes) and germline cells (463). Zebrafish (14 units) and naked mole rat (2 units) have zero significant genes, but with 6 fish and 5 animals those nulls are unpowered. (B) Level 1, within one tissue or cohort. Observed mean correlation of per-gene age slopes between cell types (filled dot) against the donor-permutation null mean (open circle). Agreement holds in mouse (observed 0.2105 against null 0.1465, p 0.022, q 0.0440), fly (0.2191 against 0.0381, p 0.0010), and worm (0.3621 against 0.1601, p 0.0120), but not in human (0.1793 against 0.2126, p 0.815). (C) Level 2, across tissues or cohorts of one species. Agreement holds only in fly, head versus body (observed 0.0867 against null 0.0122, p 0.0020, 92 units, 2,016 pairs). Mouse cross-tissue is null (0.0604 against 0.0297, p 0.103, 1,451 pairs). Human cross-cohort is null on the pair-weighted primary (0.0139 against 0.0001, p 0.0729, 6,675 pairs), but the verdict depends on weighting: equal cohort-pair weighting passes (0.0161, p 0.0260). Worm has a single stratum, so its Level 1 result is its Level 2 result. (D) Level 3, across species. The matched-gene test compares age effects for genes in the cleaned mature-to-old signature (P1m, 1,914 genes) in matched mouse-human cell-type pairs, matched by tissue and exact cell-type name. With the eligibility floor applied, pooled sign agreement is 0.391 over 294 pair-gene rows in 27 matched mouse-human pairs, against 0.5 expected by chance; without the floor it is 0.388 over 299 rows in 28 pairs. The caption pairs 0.391 with 27 pairs because 0.391 is the floored-arm value and 28 is the unfloored pair count. Rank and linear correlations are near zero (floored Spearman 0.043, Pearson 0.058). The below-chance sign result is null-sensitive: permutation p 0.026 under gene-label shuffles and 0.055 under donor-age permutations. Biological functions go the same way: 280 of 1,423 rows agree in direction, 19.7 percent, against 38.6 percent expected if mouse and human directions were independent, with formal results 0 agree, 1 disagree, and 1,422 unclear; no p value is reported for this direction-only comparison. Conclusion: the age signal is local. It exists in single cell types, agrees within a tissue in mouse, fly, and worm, agrees across tissues only in fly, and agrees across species nowhere it could be tested.

---

## Figure 3. Interneuron correlations replicate across two cohorts

- File: `report/plos-one/figures-v3/fig3_interneuron.pdf` (and .png)
- Plot script: `scripts/build_fig5_interneuron.py` (script name keeps the old figure number; it now writes fig3_interneuron; REBUILT Nov 29,
  2026 in the serif journal style; no longer a byte copy). Source design:
  `scripts/build_optimization_figures.py::fig4_interneuron`, same data
  file `results/followup-mature-interneuron-genes.csv`, same four panels,
  same common axis scale (0.012), same TRMT11 annotations, same ring
  counts (VIP 4, PVALB 8, SST 41, GABA 0, asserted by the script). Only
  the typography and spacing changed (STIX serif, larger type, more
  whitespace). Size 9.0 x 7.6 in, as before.
- Results subsection: "Interneuron correlations replicate across two
  cohorts" (tex line 322; figure tex line 328). The tex caption already exists and is used verbatim below.
- Note: interneuron is no longer an abstract headline (dropped Nov 29,
  2026); it stays as a main figure.

### Caption (exact text, from the tex)

Age slopes replicate across two brain cohorts: Mount Sinai School of Medicine (MSSM) brain samples and the Human Brain Collection Core (HBCC). Method: each point is one gene, plotted by its age slope in MSSM against its age slope in HBCC, where an age slope is the continuous-age slope from donor pseudobulk log counts per 10,000 for donors aged 30 years and older. Genes shown pass false discovery rate (FDR) correction in MSSM on the unmoderated test, a precision-weighted least squares fit. Rings mark same-direction genes also passing FDR correction in HBCC. Four interneuron subtypes are shown: vasoactive intestinal peptide interneurons (VIP), parvalbumin interneurons (PVALB), somatostatin interneurons (SST), and the broad gamma-aminobutyric acid (GABA) comparator, shown in grey. Genome-wide Pearson correlations of age slopes are VIP r 0.7523 across 1,862 genes tested in both cohorts, parvalbumin r 0.6299 across 1,797, somatostatin r 0.6996 across 1,826, and GABA r 0.4085 across 1,792. MSSM FDR gene counts are VIP 139, parvalbumin 128, somatostatin 355, and GABA 36. Same-direction genes passing FDR correction in both cohorts are VIP 4, parvalbumin 8, somatostatin 41, and GABA 0, against hypergeometric expectations of 0.60, 1.00, and 11.66 for the three subtypes, with block-permutation p 0.001 for each subtype and p 1.0 for GABA. Donors per subtype are MSSM 193 VIP, 185 parvalbumin, and 174 somatostatin, and HBCC 59 VIP, 59 parvalbumin, and 61 somatostatin. TRMT11 is the only gene passing FDR correction in all three subtypes in both cohorts at age 30 and older on the unmoderated test. Its age slopes, in log counts per 10,000 per year, are MSSM VIP 0.00227, parvalbumin 0.00205, somatostatin 0.00229, and HBCC VIP 0.00407, parvalbumin 0.00316, somatostatin 0.00280. The moderated mature check, depth-adjusted ordinary least squares (OLS), did not verify the TRMT11 intersection: under that fit no gene passes FDR correction in all three subtypes in both cohorts, so TRMT11 rests on the precision-weighted least squares fit alone. TRMT11 is labeled in each subtype panel. Conclusion: the finding is a replication of correlation between the two cohorts, strongest in the three interneuron subtypes and absent in the broad GABA comparator. No interval is reported for the genome-wide correlations.

---

## Figure 4. Cell-type fractions shift in a few specific types

- File: `report/plos-one/figures-v3/fig4_fractions.pdf` (and .png, 200 dpi)
- Size: 7.2 x 13.0 in. (was 10.5 in; raised Nov 29, 2026, serif restyle:
  measured row pitch 6.3 pt in the fly head group and 7.5 pt in the propeller
  panel at 10.5 in, while a 9.5 pt serif label needs about 11.4 pt of line
  height, so the row labels overlapped. At 13.0 in the measured pitch is
  11.2 to 11.5 pt and every label clears. Row labels: panel A 10 pt,
  panel B 9 pt, panel C 9.5 pt; q labels 9, 8.5, 9 pt.)
- Tex inclusion (Nov 29, 2026, serif swap): the tex caps Figure 4 at
  height=0.75\textheight with keepaspectratio (width stays 0.92\textwidth).
  At full text width the 13.0 in figure stands about 690 pt tall, and its
  caption runs about 154 pt, so the float is about 844 pt against a 679 pt
  text height. A fresh build with a 0.95 cap still warned "Float too large
  for page by 119.95818 pt". With the 0.75 cap the figure renders about
  0.68\textwidth wide and fits one page with its caption. Figure 2 is
  capped the same way (0.75\textheight): a fresh build warned it was
  19.45682 pt too large (caption about 154 pt). Figures 1, 3, and 5 fit
  at full width and are uncapped.
- Plot script: `scripts/build_fig1_fractions.py` (style: `scripts/figstyle.py`; script name keeps the old figure number; it now writes fig4_fractions)
- Results subsection: "Cell-type fractions shift in specific cell types
  from maturity onward" (tex line 338; figure tex line 346).
- Source data: `results/mature-all-species-composition.csv` (scan slope,
  SE, 95 percent CI, scan q `q_pooled_mature_bh`, 577-test joint BH) and
  `results/followup-mature-propeller-full-577.csv` (propeller q
  `q_propeller_pooled_577`, same 577-test correction). Exclusion reasons:
  `reports/followup-mature-fly-worm-checks.md` (posterior midgut is
  female-only in the sex split).
- Panels: (A) Human brain, Mount Sinai School of Medicine brain samples
  (MSSM), 209 mature donors, CLR slope per year, 3 rows. (B) Fruit fly,
  Aging Fly Cell Atlas (AFCA), 36 pools, and worm, 9 pools, CLR slope
  per day, 21 rows (11 head, 9 body, 1 worm). (C) Propeller confirmation,
  minus log10(propeller q) for all 24 headline rows, dashed line at
  q = 0.05.
- Counts asserted by the script: 577 tests, 39 pass; 26 fly-plus-worm
  scan passes; after the checks, 20 clean fly rows plus 1 worm row.
  The 4 propeller failures (adult ventral nervous system q 0.168,
  ejaculatory bulb q 0.638, hemocyte_body q 0.984, male accessory gland
  main cell q 0.0709) and posterior midgut (female-only) are excluded
  and named in the script. The mouse limb muscle macrophage row is NOT
  shown: it was removed as a subtissue processing-batch artifact by a
  parallel job (Nov 29, 2026). It passes the scan and propeller, so its
  absence is a removal, not a check failure.
- Note: the worm ARSC slope (+0.2275 per day) is far larger than any fly
  slope, so the worm sub-panel uses its own wider x scale; the title
  says so. The CIs in the composition file use a t critical value, so
  for small n they are wider than slope plus or minus 1.96 times SE;
  the script uses the file CIs and asserts only symmetry.

### Caption (exact text, from the tex)

Cell-type fractions shift in a few specific types from maturity to old age. Method: each fraction is one cell type's share of all cells in the organ, tested as a centered log-ratio (CLR) slope per year (human and mouse) or per day (fly and worm), where the centered log-ratio is a log scale for a cell type's share. The scan tests the slope relative to the cross-type mean. The pass bar is a false-discovery-rate-adjusted p value (q) below 0.05 from the Benjamini-Hochberg (BH) correction across one joint family of 577 fractions. (A) Human brain, Mount Sinai School of Medicine (MSSM) brain samples, 209 mature donors aged 30 years and older, dorsolateral prefrontal cortex. Centered log-ratio (CLR) slope per year, with 95 percent intervals. L6b (layer 6b) glutamatergic neurons rise (plus 0.020 per year, interval 0.010 to 0.029, p 7.3e-05, q 0.0042); oligodendrocytes rise (plus 0.017, interval 0.0086 to 0.0259, p 0.00011, q 0.0045); oligodendrocyte precursor cells fall (minus 0.012, interval minus 0.0178 to minus 0.0060, p 9.6e-05, q 0.0042). These three pass every prespecified internal sensitivity check and stand as the mammalian primary rows. (B) Fruit fly, Aging Fly Cell Atlas (AFCA), 36 pools, and worm (Caenorhabditis elegans, C. elegans), Shihong Gao atlas, 9 pools. Centered log-ratio slope per day. Twenty fly cell types and one worm cluster, age-related stressed cells (ARSC), pass every check that could be run. The worm cluster rises steeply (ARSC slope plus 0.227 per day, p 0.00267, q 0.0417), far larger than the largest fly slope (0.0378 per day, enteroendocrine cells), so the worm panel uses a wider scale. The 20 clean fly rows come from 25 scan passes minus 4 propeller failures (adult ventral nervous system cells, ejaculatory bulb cells, hemocyte cells, and male accessory gland main cells) minus posterior midgut cells, which hold only in female pools. (C) Propeller, a second statistical method for compositional data, shows directional agreement under an alternative compositional model for all 24 headline rows: each point is minus log10 of the propeller q value under the same 577-test correction, and the dashed line marks q = 0.05. Propeller tests the own-share logit slope with total-cell adjustment, a different test of the same question rather than a strict confirmation of the scan. The 24 headline rows are the scan passes that also passed propeller and the other runnable checks, excluding the mouse limb muscle macrophage row, which passed propeller (q 0.049), the total-cell refit (q 0.019), and leave-one-donor-out (LODO) yet was set aside as a processing-batch artifact and is not shown (slope minus 0.143 per month, pooled q 0.012). The three brain rows pass propeller too (L6b q 0.014, oligodendrocytes q 0.00028, precursor cells q 4.2e-06). Across 577 fractions (114 mouse, 285 human, 162 fly, 16 worm), 39 pass correction (2 mouse, 11 human, 25 fly, 1 worm). A cross-study check was impossible, since each species comes from one study, and the three brain rows come from one cohort. Conclusion: only a few specific types shift in share, and the three brain rows did not replicate with corrected significance in three smaller independent cohorts: the Human Brain Collection Core (HBCC, 64 mature donors), the Religious Orders Study and Rush Memory and Aging Project (RADC, 18 donors), and the Seattle Alzheimer's Disease Brain Cell Atlas (SEA-AD, 20 donors), all dorsolateral prefrontal cortex.

---

## Figure 5. Whole-profile drift and disorder do not rise in general

- File: `report/plos-one/figures-v3/fig5_drift.pdf` (and .png)
- Size: 7.2 x 9.0 in.
- Plot script: `scripts/build_fig4_drift.py` (script name keeps the old figure number; it now writes fig5_drift)
- Results subsections: "No uniform transcriptional drift from mature to
  old" (tex line 429; figure tex line 441) and "No general rise in disorder; gene coordination is inconclusive" (tex line 442).
- Source data: `results/followup-mature-drift-mouse.csv` (Panel A
  overall, `variant == global`, `depth == full`, and per-organ,
  `variant == per_tissue`, `depth == full`, both `linear_log_umi`) and
  `results/followup-mature-drift-human.csv` (Panel A overall and the
  depth-model strip, `variant == global`); the script asserts the
  overall and organ slopes and p values against the tex.
  `results/followup-mature-block1-residual-dispersion.csv` (Panel B1
  naive CD4 slopes for the primary, reweighted, unadjusted, and rarefied
  arms, and the per-type verdict counts for the dispersion bars; the
  script asserts the primary slope and q and the 0 of 13 / 1 of 16
  counts). The debiased CD4 slope (+0.000313, Bayesian interval
  0.000132 to 0.000492, direction probability 0.9997) and the
  gene-coordination verdict counts (Gao 0 prove, 6 do not prove, 7
  inconclusive; Yazar 0 prove, 6 do not prove, 10 inconclusive, 12
  untestable) are from the tex disorder subsection and are hard-coded in
  the script with that citation.
- Panels: (A) Whole-profile drift forest, SD change per tenth of
  lifespan, 11 rows (mouse and human overall; 4 mouse organs; 5 human
  depth models). (B1) Naive CD4 residual dispersion, primary,
  reweighted, debiased (Bayesian interval), unadjusted, rarefied.
  (B2) Verdict-count stacked bars: residual dispersion heart 0 of 13
  and blood 1 of 16; gene coordination heart 0 of 13 and blood 0 of 28.
- Note: the Bayesian mouse drift (+0.0389, region-of-practical-
  equivalence probability 0.449) is a caption note only, not plotted:
  it is a different interval type.

### Caption (exact text, from the tex)

Whole-profile drift and disorder do not rise in general. (A) Whole-profile drift, measured as Hellinger distance from a mature reference (18-month mice; human donors aged 30 to 39), where Hellinger distance is a distance between two expression profiles. Slopes are standard deviations (SD) per tenth of lifespan, with 95 percent intervals. Mouse (14 mice aged 18 to 30 months) shows no significant slope (minus 0.014 SD per tenth of lifespan, interval minus 0.139 to plus 0.111, p 0.82) and a wide interval, so absence is undecided; human (407 donors) shows no significant slope (minus 0.007, interval minus 0.034 to plus 0.020, p 0.61), and the interval excludes large drift but not a small effect. A Bayesian refit of mouse drift agrees: posterior mean plus 0.039 per 0.4 years, 94 percent interval minus 0.100 to plus 0.177, probability of a positive effect 0.71, and probability 0.449 inside the region of practical equivalence. Mouse organs disagree in sign: lung falls (minus 0.194, p 0.021, 10 mice) and kidney falls (minus 0.231, p 0.057, 11 mice), while limb muscle rises (plus 0.286, p 0.043, 12 mice) and spleen rises (plus 0.453, p 0.057, 10 mice). Human drift also depends on the depth model: the inverse-square-root model is nominally positive (plus 0.030, interval 0.0002 to 0.060, p 0.049) while the linear (minus 0.0071, p 0.61), quadratic (minus 0.0064, p 0.64), and spline (minus 0.0065, p 0.64) models are slightly negative; the unadjusted model is plus 0.063 (p 0.082) and the combined linear plus inverse-square-root model is plus 0.010 (p 0.57). (B) Disorder. Left: residual dispersion, how much single genes vary between cells after removing the average trend, in Yazar et al. blood naive thymus-derived CD4-positive alpha-beta T cells (naive CD4 T cells), the one passing type. The primary slope is plus 0.00071 per decade (interval 0.00046 to 0.00097, p 5.2e-08, false-discovery-rate-adjusted p value (q) 8.3e-07, 777 donors); the reweighted slope is plus 0.00080 (p 1.2e-06); after removing finite-cell-count bias it is plus 0.00031 per decade (Bayesian 95 percent equal-tailed interval 0.00013 to 0.00049, direction probability 0.9997); the unadjusted slope is plus 0.000034 (p 0.81) and the rarefied slope is plus 0.000080 (p 0.80). About 56 percent of the raw signal is bias in the mature window (66.4 percent in the full-range analysis). Right: result counts. Residual dispersion passes in 0 of 13 heart types (11 do-not-prove, 2 inconclusive) and 1 of 16 blood cell types (13 do-not-prove, 2 inconclusive, 1 proves); the 16 blood types are evaluable types only, and 12 further Yazar et al. blood types are untestable for dispersion. Gene coordination passes in 0 of 13 heart types (6 do-not-prove, 7 inconclusive) and 0 of 28 blood cell types (6 do-not-prove, 10 inconclusive, 12 untestable). Conclusion: whole-profile drift shows no general rise, and disorder rises in only one blood cell type, with gene coordination inconclusive in both datasets.

---

## What the insertion step must do (follow-up, not this job)

1. Insert Figures 1 to 5 into the tex at the Results subsections above,
   with the captions above; change the checker (3 to 5 main figures);
   rebuild the PDF, zip, docx, and deck.
2. Put the five figures into the Google Doc and verify all five are
   visible (the Doc currently shows at most 2 figures).
3. Verify the macrophage removal has landed before inserting Figure 4:
   the Figure 4 caption says the macrophage row was removed.
4. The Doc abstract's cross-study caveat sentence ("A cross-study check
   was impossible, since each species comes from one study") is still
   absent from the Doc abstract; it is carried in the Figure 4 caption
   here and in the Results, but the abstract flag to Reza is still open.
