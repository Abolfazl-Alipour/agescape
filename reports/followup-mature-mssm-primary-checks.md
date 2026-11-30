# Total-cell refit and LODO for the three MSSM primary fraction rows

Script: scripts/run_followup_mature_mssm_primary_checks.py. Method is identical to scripts/run_mature_composition_complete.py (total_cell_fit, fit_row, clr_table): CLR with 0.5 pseudocount, OLS on age plus sex for the primary model, total-cell refit adds log total recovered eligible cells per donor, LODO refits the primary model leaving out one donor at a time.

These three rows were original survivors of the 431 family, so the mature secondary-checks run skipped them (it only checks new mature passes). Their Table 4 total-cell/LODO cells previously read "pass (primary rows pass every check)" from the tex line 255 claim. The numbers below replace that wording.

## Self-checks

1. Recomputed total-cell fits for all 399 stratum/cell-type combinations reproduce the five committed rows of results/followup-mature-composition-secondary-checks.csv (total_pvalue, q_total_refit_family, q_total_bh) to 1e-9 relative; worst relative difference 2.26e-13.
2. Primary model refits reproduce results/mature-all-species-composition.csv effects and p-values for the three rows to 1e-9 relative.

## Results

| Cell type | Primary effect (CLR/year) | Primary p | Total-cell effect | Total-cell p | Total-cell q (refit family) | Total-cell q (MSSM stratum) | LODO fits | LODO slope range | LODO max p | LODO same sign | LODO max abs change (donor) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| L6b glutamatergic neuron of the primary motor cortex | 0.0197653 | 7.29752e-05 | 0.0199481 | 5.49979e-05 | 0.0108084 | 0.00067722 | 209 | 0.0176038 to 0.0211824 | 0.000309785 | True | 0.0021615 (Donor_663) |
| oligodendrocyte | 0.0172692 | 0.000109298 | 0.0176706 | 2.481e-05 | 0.0098992 | 0.00062025 | 209 | 0.015531 to 0.0188601 | 0.000351438 | True | 0.0017382 (Donor_2) |
| oligodendrocyte precursor cell | -0.0118956 | 9.54529e-05 | -0.0119787 | 8.12664e-05 | 0.0108084 | 0.00067722 | 209 | -0.0128835 to -0.0112261 | 0.000238669 | True | 0.000987945 (Donor_2) |

## Verdicts

- L6b glutamatergic neuron of the primary motor cortex: total-cell refit pass (q 0.01081 refit family, q 0.0006772 MSSM stratum); LODO pass (209 fits, same sign True, max p 0.0003098).
- oligodendrocyte: total-cell refit pass (q 0.009899 refit family, q 0.0006203 MSSM stratum); LODO pass (209 fits, same sign True, max p 0.0003514).
- oligodendrocyte precursor cell: total-cell refit pass (q 0.01081 refit family, q 0.0006772 MSSM stratum); LODO pass (209 fits, same sign True, max p 0.0002387).

Total-cell refit family size: 399 fits. MSSM_DLPFC stratum family size: 25 fits.
