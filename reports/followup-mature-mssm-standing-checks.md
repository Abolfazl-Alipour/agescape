# Total-cell refit and LODO for the two remaining MSSM standing fraction rows

Script: scripts/run_followup_mature_mssm_standing_checks.py. Method is identical to scripts/run_mature_composition_complete.py (total_cell_fit, fit_row, clr_table): CLR with 0.5 pseudocount, OLS on age plus sex for the primary model, total-cell refit adds log total recovered eligible cells per donor, LODO refits the primary model leaving out one donor at a time.

These two rows were original survivors of the 431 family, so the mature secondary-checks run skipped them (it only checks new mature passes). Their Table 4 total-cell/LODO cells previously read "not verified (total-cell and leave-one-donor-out results have not been verified for this association)". The numbers below replace that wording. Companion run: commit f6d6932 did the same for the three MSSM primary rows.

## Self-checks

1. Recomputed total-cell fits for all 399 stratum/cell-type combinations reproduce the five committed rows of results/followup-mature-composition-secondary-checks.csv (total_pvalue, q_total_refit_family, q_total_bh) to 1e-9 relative; worst relative difference 2.26e-13.
2. Primary model refits reproduce results/mature-all-species-composition.csv effects and p-values for the two rows to 1e-9 relative.

## Results

| Cell type | Primary effect (CLR/year) | Primary p | Total-cell effect | Total-cell p | Total-cell q (refit family) | Total-cell q (MSSM stratum) | LODO fits | LODO slope range | LODO max p | LODO same sign | LODO max abs change (donor) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GABAergic neuron | -0.0117586 | 0.00158196 | -0.0115242 | 0.00142881 | 0.051827 | 0.00714407 | 209 | -0.0125698 to -0.0105629 | 0.00468573 | True | 0.00119576 (Donor_288) |
| sst GABAergic cortical interneuron | -0.0126459 | 0.00316176 | -0.0121218 | 0.00127896 | 0.0510306 | 0.00714407 | 209 | -0.0153911 to -0.0115078 | 0.00711147 | True | 0.00274518 (Donor_783) |

## Verdicts

- GABAergic neuron: total-cell refit fail (q 0.05183 refit family, q 0.007144 MSSM stratum); LODO pass (209 fits, same sign True, max p 0.004686).
- sst GABAergic cortical interneuron: total-cell refit fail (q 0.05103 refit family, q 0.007144 MSSM stratum); LODO pass (209 fits, same sign True, max p 0.007111).

Total-cell refit family size: 399 fits. MSSM_DLPFC stratum family size: 25 fits.
