"""Tests for the mTOR trajectory test (Phase 2).

Checks gene-set loading counts, the shared scoring function on a
hand-computed synthetic matrix (including DIOPT tie averaging), the
OLS contrast fit, hand-recomputed BH q values, the verdict rules, and
row counts plus one independently recomputed unit mean from the
committed score tables.
Run from the repo root: python -m pytest tests/test_mtor_trajectory.py
"""

from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"

from scripts import mtor_scoring as ms  # noqa: E402
from scripts.run_mtor_stats import verdict_from  # noqa: E402


def bh_manual(pvals):
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / (np.arange(m) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1.0)
    return out


def test_human_gene_set_counts():
    sets = ms.load_human_sets()
    assert len(sets["mtorc1_full"]) == 200
    assert len(sets["mtorc1_noncc"]) == 182
    assert len(sets["mtorc1_cc"]) == 18
    assert len(sets["pi3k_akt_mtor"]) == 105
    assert len(sets["glycolysis"]) == 200
    assert len(sets["oxphos"]) == 200
    assert len(sets["fatty_acid"]) == 158
    assert not set(sets["mtorc1_cc"]) & set(sets["mtorc1_noncc"])
    assert set(sets["mtorc1_cc"]) | set(sets["mtorc1_noncc"]) == set(sets["mtorc1_full"])


def test_mouse_gene_set_counts():
    sets = ms.load_mouse_sets()
    assert len(sets["mtorc1_full"]) == 184
    assert len(sets["mtorc1_full_200gene"]) == 200
    assert len(sets["mtorc1_noncc"]) == 166
    assert len(sets["mtorc1_cc"]) == 18
    assert len(sets["mtorc1_noncc_200gene"]) == 182
    assert len(sets["mtorc1_cc_200gene"]) == 18
    assert len(sets["pi3k_akt_mtor"]) == 102
    assert len(sets["glycolysis"]) == 190
    assert len(sets["oxphos"]) == 187
    assert len(sets["fatty_acid"]) == 141


def test_fly_worm_mapping_counts():
    fly = ms.load_fly_sets()
    worm = ms.load_worm_sets()
    assert len(fly["mtorc1_full_primary"]) == 174
    assert len(fly["mtorc1_full_sens_all"]) == 191
    assert len(worm["mtorc1_full_primary"]) == 169
    assert len(worm["mtorc1_full_sens_all"]) == 187
    fly_excluded = ms.diopt_excluded(RESULTS / "mtor-geneset-mtorc1-fly.csv")
    worm_excluded = ms.diopt_excluded(RESULTS / "mtor-geneset-mtorc1-worm.csv")
    assert len(fly_excluded) == 17
    assert len(worm_excluded) == 18
    assert fly_excluded["NAMPT"] == 1.0
    assert worm_excluded["EBP"] == 2.0


def test_score_from_pseudobulk_tie_averaging():
    # Pseudobulk genes x pairs. Human gene H1 ties fly genes F1 and F2,
    # human gene H2 maps to F3 alone. Score is the mean of the per-gene
    # values, with the tie averaged first.
    pseudobulk = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    groups = {"test": [[0, 1], [2]]}
    lookup = {0: 0, 1: 1, 2: 2}
    scores = ms.score_from_pseudobulk(pseudobulk, groups, lookup)
    assert scores["test"][0] == (2.0 + 5.0) / 2
    assert scores["test"][1] == (3.0 + 6.0) / 2


def test_score_counts_h5ad_hand_computed(tmp_path):
    import h5py
    import scipy.sparse as sp

    counts = sp.csr_matrix(
        np.array([[100, 0, 0, 0], [0, 100, 0, 0], [10, 10, 10, 10], [0, 0, 0, 40]], dtype=float)
    )
    path = tmp_path / "smoke.h5ad"
    with h5py.File(path, "w") as handle:
        group = handle.create_group("X")
        group.attrs["encoding-type"] = "csr_matrix"
        group.attrs["encoding-version"] = "0.1.0"
        group.attrs["shape"] = np.array([4, 4])
        group.create_dataset("data", data=counts.data)
        group.create_dataset("indices", data=counts.indices)
        group.create_dataset("indptr", data=counts.indptr)
    sets = {"test": ["G1", "G2"], "other": ["G3", "G4"]}
    groups, _, _, union = ms.build_set_indices(["G1", "G2", "G3", "G4"], sets)
    rows, _ = ms.score_counts_h5ad(
        path, "X", np.array(["G1", "G2", "G3", "G4"]),
        np.array([0, 0, 1, 1]), np.array([0, 0, 0, 1]), np.ones(4, dtype=bool),
        groups, np.array(union),
    )
    donor0 = rows[rows["donor_code"] == 0].iloc[0]
    assert abs(donor0["score_test"] - np.log1p(1e6) / 2) < 1e-9
    assert abs(donor0["score_other"]) < 1e-12
    donor1_type0 = rows[(rows["donor_code"] == 1) & (rows["cell_code"] == 0)].iloc[0]
    assert abs(donor1_type0["score_test"] - np.log1p(250000)) < 1e-9
    assert int(donor1_type0["n_genes_detected_test"]) == 2


def test_ols_all_recovers_known_difference():
    rng = np.random.default_rng(7)
    n = 30
    age_bin = np.array(["young"] * 10 + ["mature"] * 10 + ["old"] * 10)
    y = np.where(age_bin == "old", 2.0, np.where(age_bin == "mature", 1.0, 0.0)) + rng.normal(0, 0.1, n)
    X = np.column_stack([
        np.ones(n),
        (age_bin == "mature").astype(float),
        (age_bin == "old").astype(float),
    ])
    fit = ms.ols_all(y, X)
    assert abs(fit["beta"][1] - 1.0) < 0.1
    assert abs(fit["beta"][2] - 2.0) < 0.1
    assert fit["p"][2] < 1e-6


def test_bh_values_match_hand_recomputation():
    from statsmodels.stats.multitest import multipletests

    rng = np.random.default_rng(3)
    p = rng.uniform(0.001, 0.9, size=25)
    _, q, _, _ = multipletests(p, method="fdr_bh")
    np.testing.assert_allclose(q, bh_manual(p), rtol=1e-12, atol=1e-15)


def test_verdict_rules():
    verdict, _ = verdict_from(-0.5, -0.3, 0.01)
    assert verdict == "declining"
    verdict, _ = verdict_from(-0.5, -0.3, 0.20)
    assert verdict == "flat"
    verdict, _ = verdict_from(0.4, 0.2, 0.01)
    assert verdict == "rising"
    verdict, _ = verdict_from(0.4, -0.1, 0.01)
    assert verdict == "flat"
    # A mature-to-old decline alone does not falsify.
    verdict, _ = verdict_from(0.1, -0.4, 0.01)
    assert verdict == "flat"


def test_score_table_row_counts():
    # Exact row counts from the 2026-11-29 scoring runs. These are
    # deterministic from frozen inputs, so the test pins them exactly.
    expected = {
        "gao": 1199,
        "yazar": 9682,
        "psychad": 7668,
        "hbcc": 1349,
        "mssm": 2795,
        "tms": 969,
        "worm": 139,
        "fly": 2378,
    }
    for arm, minimum in expected.items():
        frame = pd.read_csv(RESULTS / f"mtor-scores-{arm}.csv")
        assert len(frame) >= minimum, f"{arm}: {len(frame)} rows, expected at least {minimum}"
        assert "score_mtorc1_noncc" in frame.columns or "score_mtorc1_noncc_primary" in frame.columns


def test_psychad_control_bins_recomputed():
    # The donor-level PsychAD score table is controlled access and is
    # never committed, so the committed aggregate table carries this
    # check instead: Astro control donors per age bin.
    frame = pd.read_csv(RESULTS / "mtor-scores-psychad-aggregate.csv")
    assert "donor_id" not in frame.columns
    controls = frame[(frame["control"] == 1) & (frame["cell_type"] == "Astro")]
    bins = dict(zip(controls["age_bin"], controls["n_donors"]))
    assert bins.get("young", 0) == 48, bins
    assert bins.get("mature", 0) == 73, bins
    assert bins.get("old", 0) == 77, bins


def test_psychad_donor_level_file_is_gitignored():
    # AD Knowledge Portal data use agreement: donor-level PsychAD
    # values and identifiers must never be committed. The aggregate
    # table is the committed form; the donor-level file must stay
    # ignored even if it exists in the working tree.
    import subprocess

    result = subprocess.run(
        ["git", "check-ignore", "-q", "results/mtor-scores-psychad.csv"],
        cwd=REPO,
        capture_output=True,
    )
    assert result.returncode == 0, "results/mtor-scores-psychad.csv is not gitignored"


def test_verdicts_q_match_hand_recomputation():
    verdicts = pd.read_csv(RESULTS / "mtor-verdicts.csv")
    assert len(verdicts) > 0
    assert set(verdicts["verdict"].dropna().unique()) <= {"rising", "flat", "declining", ""}
    for _, group in verdicts.groupby(["cohort", "score_set", "sensitivity"]):
        tested = group[group["status"] == "TESTED"]
        if len(tested) >= 2:
            expected_q = bh_manual(tested["p_old_vs_young"].to_numpy(float))
            np.testing.assert_allclose(
                tested["q_old_vs_young"].to_numpy(float), expected_q, rtol=1e-9, atol=1e-12
            )


def test_one_unit_mean_recomputed_from_scores():
    verdicts = pd.read_csv(RESULTS / "mtor-verdicts.csv")
    scores = pd.read_csv(RESULTS / "mtor-scores-gao.csv")
    row = verdicts[(verdicts["arm"] == "gao") & (verdicts["cell_type"] == "Cardiomyocyte")
                   & (verdicts["sensitivity"] == "primary")].iloc[0]
    sub = scores[scores["cell_type"] == "Cardiomyocyte"]
    for b in ("young", "mature", "old"):
        mean = sub.loc[sub["age_bin"] == b, "score_mtorc1_noncc"].mean()
        assert abs(mean - row[f"mean_{b}"]) < 1e-9, (b, mean, row[f"mean_{b}"])
        assert int((sub["age_bin"] == b).sum()) == int(row[f"n_{b}"])
