"""Aggregate the PsychAD donor-level mTOR scores for commit.

The donor-level file results/mtor-scores-psychad.csv is controlled
access under the AD Knowledge Portal data use agreement and must never
be committed (see .gitignore and report/manuscript-aging-mechanisms.md:
only aggregate regression results are shared). This script collapses
it to per cell type, age bin, and control group: donor counts,
present-donor counts, and mean and standard deviation of every score.
The aggregate is safe to commit and reproduces every PsychAD headline
number in the report. The donor-level file stays on Beast, untracked.

Run from the repo root: python -m scripts.make_mtor_psychad_aggregate
"""

from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
SCORES = [
    "score_mtorc1_full",
    "score_mtorc1_noncc",
    "score_mtorc1_cc",
    "score_pi3k_akt_mtor",
    "score_glycolysis",
    "score_oxphos",
    "score_fatty_acid",
]


def main() -> int:
    frame = pd.read_csv(REPO / "results" / "mtor-scores-psychad.csv")
    rows = []
    for (cell_type, age_bin, control), sub in frame.groupby(["cell_type", "age_bin", "control"]):
        present = sub[sub["present"] == True]  # noqa: E712
        row = {
            "cell_type": cell_type,
            "age_bin": age_bin,
            "control": int(control),
            "n_donors": len(sub),
            "n_present": len(present),
            "mean_library": (float(present["library"].mean()) if len(present) else float("nan")),
        }
        for score in SCORES:
            row[f"mean_{score}"] = float(present[score].mean()) if len(present) else float("nan")
            row[f"sd_{score}"] = float(present[score].std(ddof=1)) if len(present) > 1 else float("nan")
        rows.append(row)
    out = pd.DataFrame(rows).sort_values(["cell_type", "control", "age_bin"])
    path = REPO / "results" / "mtor-scores-psychad-aggregate.csv"
    out.to_csv(path, index=False)
    print(f"wrote {path} ({len(out)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
