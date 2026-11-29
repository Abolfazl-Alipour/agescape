"""Independent verification of headline numbers.

Recomputes group means and old-vs-young contrasts for every headline
unit directly from the score CSVs with statsmodels OLS (an independent
implementation from the one in scripts/run_mtor_stats.py) and checks
them against results/mtor-verdicts.csv. Also hand-checks the Gao BH
q values. Any mismatch raises.
"""

import numpy as np
import pandas as pd
import statsmodels.api as sm

R = "/home/reza/projects/agescape-revision/results"

HEADLINES = [
    ("gao", "Cardiomyocyte", "score_mtorc1_noncc", "primary"),
    ("yazar", "naive thymus-derived CD4-positive, alpha-beta T cell", "score_mtorc1_noncc", "primary"),
    ("yazar", "naive thymus-derived CD8-positive, alpha-beta T cell", "score_mtorc1_noncc", "primary"),
    ("yazar", "natural killer cell", "score_mtorc1_noncc", "primary"),
    ("yazar", "central memory CD4-positive, alpha-beta T cell", "score_mtorc1_noncc", "primary"),
    ("yazar", "regulatory T cell", "score_mtorc1_noncc", "primary"),
    ("yazar", "CD14-positive monocyte", "score_mtorc1_noncc", "primary"),
    ("psychad", "EN_L2_3_IT", "score_mtorc1_noncc", "primary"),
    ("psychad", "OPC", "score_mtorc1_noncc", "primary"),
    ("psychad", "Astro", "score_mtorc1_noncc", "primary"),
    ("psychad", "Micro", "score_mtorc1_noncc", "primary"),
    ("psychad", "Endo", "score_mtorc1_noncc", "primary"),
    ("psychad", "VLMC", "score_mtorc1_noncc", "primary"),
    ("psychad", "IN_LAMP5_LHX6", "score_mtorc1_noncc", "primary"),
    ("hbcc", "L2/3 intratelencephalic projecting glutamatergic neuron", "score_mtorc1_noncc", "primary"),
    ("mssm", "L2/3 intratelencephalic projecting glutamatergic neuron", "score_mtorc1_noncc", "primary"),
    ("tms", "All_cells", "score_mtorc1_noncc", "primary"),
    ("worm", "Neuron", "score_mtorc1_noncc_primary", "primary"),
    ("worm", "Muscle", "score_mtorc1_noncc_primary", "primary"),
    ("worm", "Pharynx", "score_mtorc1_noncc_primary", "primary"),
    ("fly", "Johnston organ neuron", "score_mtorc1_noncc_primary", "primary"),
    ("fly", "gamma Kenyon cell", "score_mtorc1_noncc_primary", "primary"),
    ("fly", "outer photoreceptor cell", "score_mtorc1_noncc_primary", "primary"),
    ("fly", "indirect flight muscle", "score_mtorc1_noncc_primary", "primary"),
]

verdicts = pd.read_csv(f"{R}/mtor-verdicts.csv")
fails = 0
for arm, ct, score, sens in HEADLINES:
    sc = pd.read_csv(f"{R}/mtor-scores-{arm}.csv")
    sub = sc[sc["cell_type"] == ct].copy()
    if arm == "psychad":
        sub = sub[(sub["control"] == 1) & (sub["present"] == True)]
    if arm == "tms":
        sub = sub[sub["cohort"] == "TMS_Heart_and_Aorta"] if ct == "All_cells" else sub
    vrows = verdicts[(verdicts["arm"] == arm) & (verdicts["cell_type"] == ct)
                     & (verdicts["score_set"] == score) & (verdicts["sensitivity"] == sens)]
    if arm == "tms" and ct == "All_cells":
        vrows = vrows[vrows["cohort"] == "TMS_Heart_and_Aorta"]
    assert len(vrows) == 1, (arm, ct, len(vrows))
    v = vrows.iloc[0]
    bins = ["mature30", "mature50", "old70"] if arm == "fly" else ["young", "mature", "old"]
    labels = ["young", "mature", "old"]
    for b, lab in zip(bins, labels):
        m = sub.loc[sub["age_bin"] == b, score].mean()
        n = int((sub["age_bin"] == b).sum())
        if abs(m - v[f"mean_{lab}"]) > 1e-9 or n != int(v[f"n_{lab}"]):
            print("MEAN/N MISMATCH", arm, ct, b, m, v[f"mean_{lab}"], n, v[f"n_{lab}"])
            fails += 1
    d = sub[sub["age_bin"].isin(bins)].copy()
    X = pd.DataFrame({"const": np.ones(len(d))}, index=d.index)
    for b in bins[1:]:
        X[f"bin_{b}"] = (d["age_bin"] == b).astype(float)
    if arm in ("gao", "yazar", "psychad", "hbcc", "mssm", "fly"):
        male = (d["sex"].astype(str).str.lower() == "male").astype(float)
        if male.nunique() > 1:
            X["sex_male"] = male.to_numpy()
    fit = sm.OLS(d[score].to_numpy(float), X.to_numpy(float)).fit()
    diff = fit.params[2]
    p = fit.pvalues[2]
    if abs(diff - v["diff_old_vs_young"]) > 1e-6 or abs(p - v["p_old_vs_young"]) > 1e-6:
        print("CONTRAST MISMATCH", arm, ct, diff, v["diff_old_vs_young"], p, v["p_old_vs_young"])
        fails += 1
    print(f"OK {arm} {ct}: old-young diff {diff:+.4f} p {p:.4g} (verdict {v['verdict']})")

# Hand-check Gao BH q values for the primary noncc family.
g = verdicts[(verdicts["arm"] == "gao") & (verdicts["sensitivity"] == "primary")
             & (verdicts["score_set"] == "score_mtorc1_noncc") & (verdicts["status"] == "TESTED")]
p = g["p_old_vs_young"].to_numpy(float)
m = len(p)
order = np.argsort(p)
ranked = p[order] * m / (np.arange(m) + 1)
q = np.minimum.accumulate(ranked[::-1])[::-1]
expected = np.empty(m)
expected[order] = np.minimum(q, 1.0)
got = g["q_old_vs_young"].to_numpy(float)
assert np.allclose(got, expected, rtol=1e-9, atol=1e-12), (got, expected)
print("OK Gao BH q hand-check:", dict(zip(g["cell_type"], np.round(got, 4))))

# Gao no_encode cardiomyocyte check.
sc = pd.read_csv(f"{R}/mtor-scores-gao.csv")
cm = sc[(sc["cell_type"] == "Cardiomyocyte") & (sc["study"] != "ENCODE v4 (Snyder)")]
v = verdicts[(verdicts["arm"] == "gao") & (verdicts["cell_type"] == "Cardiomyocyte")
             & (verdicts["sensitivity"] == "no_encode")].iloc[0]
for b in ("young", "mature", "old"):
    assert int((cm["age_bin"] == b).sum()) == int(v[f"n_{b}"]), (b, (cm["age_bin"] == b).sum(), v[f"n_{b}"])
    assert abs(cm.loc[cm["age_bin"] == b, "score_mtorc1_noncc"].mean() - v[f"mean_{b}"]) < 1e-9
print("OK Gao no-ENCODE cardiomyocyte bins:", {b: int((cm['age_bin'] == b).sum()) for b in ("young", "mature", "old")})

print("FAILURES:", fails)
assert fails == 0
print("ALL HEADLINE NUMBERS VERIFIED")
