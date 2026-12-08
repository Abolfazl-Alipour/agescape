# Agescape: Conserved Aging Explorer

**Subtitle:** within mouse; cross-species conservation not established

Agescape is a reproducible analysis of mouse, human, naked mole-rat, fruit fly, worm, and zebrafish aging data. It tests how a mouse-derived transcriptional signature behaves across cohorts and cell types, how cell-type fractions within organs change with age, how whole-expression vectors move relative to young references, how transcriptional noise depends on UMI sampling, and how a published mammalian methylation clock performs under explicit predictive metrics. The static explorer is no longer the primary scientific artifact.

## Current manuscript

The primary manuscript is Paper 1, the uniformity paper:
[`report/plos-one/final-plos-one.tex`](report/plos-one/final-plos-one.tex).
The tex at tag biorxiv-v1-2026-12-08 is the manuscript submitted to bioRxiv on Dec 8, 2026 (package agescape-b3a20d2). Do not edit the tex on master without a new decision; the Google Doc is the working copy for future revisions. Paper 2 (mTOR/transport) lives in the
separate public repo `agescape-mtor`. The project design and reviewer guide
are in [`PROJECT_OVERVIEW.md`](PROJECT_OVERVIEW.md). Operational details are
in [`HANDOFF.md`](HANDOFF.md). `PLAN.md` and `KICKOFF.md` are historical
documents.

## Main results

Paper 1 (mature 30-plus window, pooled family of 577 fraction tests):

1. 577 cell-type fraction tests, 39 pass (mouse 114 tests / 2 pass, human
   285 / 11, fly 162 / 25, worm 16 / 1). Headline MSSM brain rows: L6b
   glutamatergic neurons +0.020/yr (q 0.00421), oligodendrocytes +0.017/yr
   (q 0.00450), oligodendrocyte precursor cells -0.012/yr (q 0.00424).
   20 fly rows and 1 worm cluster (ARSC) pass every check that could be run.
2. Propeller check over all 577 rows: 68 pass, 32 of the 39 scan passes also
   pass, sign agreement 478 of 577.
3. Concentration falls in heart and blood: scatter falls in Gao heart
   (-0.0723, p 0.041) and Yazar blood (-0.0197, p 6.69e-05); Shannon falls in
   Yazar blood (-0.0298, p 0.0036); the stricter mature-silent ectopic count falls in both
   (Gao -0.127, p 0.031; Yazar -0.033, p 0.0031). MSSM brain pooled null;
   microglia rise on all three measures.
4. Cleaned mature-to-old signature: 1,914 genes (1,119 up, 795 down), 1,724 human orthologs,
   36 of 151 units eligible.
5. Hierarchy: per-cell-type level, 311 units. Within-tissue level: mouse passes (q 0.0440), human
   null. Whole-species level: fly head-vs-body passes (p 0.0020). Cross-species level: matched-gene
   pooled sign agreement 0.391 floored / 0.388 unfloored; pathway 0 agree,
   0 disagree, 1,423 unclear of 1,423.
6. Drift: whole profiles do not drift. Mouse Hellinger null (p 0.816),
   human null (p 0.611). The one surviving candidate is naive CD4 residual
   dispersion (+0.00071/decade, debiased +0.000313).
7. Interneuron: MSSM-HBCC correlations VIP r 0.7523, parvalbumin 0.6299,
   somatostatin 0.6996; TRMT11 is the only shared gene in all three subtypes
   in both cohorts; SEA-AD middle temporal gyrus (15 donors) does not
   replicate the gene program.
8. Published signatures: Harries 6-gene and Peters 1,497-gene survive;
   Sood 150-probe and de Magalhaes 73-gene do not.

Every public number is generated from a committed aggregate result table.
The manuscript does not use the app as its source of evidence. The numbers
above are verified by `python3 scripts/verify_paper1_numbers.py` (19/19
checks); see `REPRODUCE.md`.

## AI-assistance disclosure

AI coding agents assisted with analysis implementation and review under human direction. The 2026-10-14 takeover audit found and replaced an earlier synthetic-data result. Current verification checks compare app exports and selected analysis outputs with committed result tables. These checks do not replace scientific review or independent reproduction.

## Reproduce and verify

Full instructions are in [`REPRODUCE.md`](REPRODUCE.md). Quick start:

```bash
git clone https://github.com/Abolfazl-Alipour/agescape.git
cd agescape
conda env create -f environment.yml
conda activate agescape
export AGESCAPE_DATA_ROOT=/path/to/your/data
python scripts/fetch_data.py
python scripts/fetch_census_h5ads.py
python scripts/fetch_sea_ad.py
pytest -v
```

Then run the 24-step Paper 1 pipeline in order (see `REPRODUCE.md` section 3)
and verify the headline numbers:

```bash
python3 scripts/verify_paper1_numbers.py
```

Expect 19/19 PASS. The figure builders run from committed files only:

```bash
bash scripts/build_all_figures.sh
python3 scripts/build_si_figures.py
```

Do NOT run `scripts/run_all.py` for Paper 1; it is superseded by the 24-step
list in `REPRODUCE.md`. Do NOT run the paper-2-only scripts (transport,
held-out, reverse, organ sweep, hyperfunction). The Bayesian stage uses a
separate environment:

```bash
conda env create -f environment-bayesian.yml
conda activate agescape-bayesian
```

Do NOT run `scripts/run_mature_bayesian_human_drift.py` expecting a Paper 1
number: it did not converge, and the manuscript reports no mature human
Bayesian drift numbers.

The PsychAD stage requires separately authorized inputs under
`data/external/dlpfc-atlas/` (AD Knowledge Portal data use agreement,
Synapse `syn62064518`). Only the committed aggregates reproduce the Paper 1
PsychAD numbers; rebuilding the slopes from scratch needs the RDS. See
`data/README.md`. Do not commit Synapse credentials, controlled RDS files,
donor-level scores, or donor identifiers from controlled data.

Optional manifests download large public objects, so use
`python scripts/fetch_data.py --only <target-filename>` when only one arm
is needed.

## Repository layout

```text
scripts/          Analysis pipelines, exporters, and verification gates
src/              Shared analysis utilities and signature definitions
results/          Committed aggregate result tables
figures/          Generated scientific figures
report/           Manuscript and analysis reports
notes/            QC, methods, audits, and review records
app/              Static explorer and contracted JSON exports
tests/            Numerical, security, and reproducibility tests
data/manifest/    Public raw-data versions, sources, dates, and checksums
```

## Data-use acknowledgment

The results published here are in whole or in part based on data obtained from the AD Knowledge Portal (NIH-NIA, U24AG061340). See [`notes/adkp-data-use-verification.md`](notes/adkp-data-use-verification.md) for the inspected terms and aggregate-output boundary.

## License

Code: [MIT](LICENSE). Report and figures: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source datasets retain their own terms and access conditions.
