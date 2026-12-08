#!/usr/bin/env python3
"""Verify paper-1 headline numbers against the committed results CSVs.

Read-only: this script reads files under results/ and prints PASS/FAIL
per check with the expected and actual values. It writes or modifies no
file. Exit code 0 only if every check passes, non-zero otherwise.

Expected values come from report/plos-one/final-plos-one.tex (FROZEN) at
the lines cited per check; the numbers were cross-checked against
~/workspace/paper1-repro/pipeline-map.md sections 2 and 6 before coding.
Tolerances: tex values are rounded, so slopes are compared with absolute
tolerance 0.001, p and q values with 2 percent relative tolerance, and
pooled sign agreement / direction percentages with 0.0005 / 0.1 points.
Row counts and verdict counts are exact.

CSV reading uses pandas when available and falls back to the csv stdlib
module when pandas is not installed; no other third-party package is used.
"""

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RESULTS = REPO / "results"

try:
    import pandas as pd
    _HAVE_PANDAS = True
except ImportError:  # pragma: no cover - pandas-absent envs
    import csv
    pd = None
    _HAVE_PANDAS = False


def read_rows(name):
    """Read a committed results CSV as a list of dicts (all values str)."""
    path = RESULTS / name
    if not path.exists():
        raise FileNotFoundError(f"Missing committed file: {path}")
    if _HAVE_PANDAS:
        frame = pd.read_csv(path, dtype=str, keep_default_na=False)
        return [dict(row) for row in frame.to_dict("records")]
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def f(row, column):
    return float(row[column])


def close(actual, expected, rtol=0.02, atol=0.0):
    return abs(actual - expected) <= atol + rtol * abs(expected)


class Checker:
    def __init__(self):
        self.results = []

    def check(self, name, passed, expected, actual):
        self.results.append((name, bool(passed), str(expected), str(actual)))
        print(f"{'PASS' if passed else 'FAIL'}  {name}: "
              f"expected {expected}, got {actual}")

    def finish(self):
        failed = [r for r in self.results if not r[1]]
        print(f"\n{len(self.results) - len(failed)}/{len(self.results)} "
              f"checks passed ({'pandas' if _HAVE_PANDAS else 'csv stdlib'} "
              f"CSV reader)")
        if failed:
            print("Failing checks:")
            for name, _, expected, actual in failed:
                print(f"  - {name}: expected {expected}, got {actual}")
        return 0 if not failed else 1


def check_composition(c):
    rows = read_rows("mature-all-species-composition.csv")
    c.check("577-test family: row count (tex L253-258)",
            len(rows) == 577, 577, len(rows))
    passes = [r for r in rows if f(r, "q_pooled_mature_bh") < 0.05]
    c.check("577-test family: passes at q < 0.05 (tex L253-258)",
            len(passes) == 39, 39, len(passes))
    want_counts = {"Mouse": 114, "Human": 285,
                   "Fruit fly": 162, "C. elegans": 16}
    for species, want in want_counts.items():
        got = sum(1 for r in rows if r["species"] == species)
        c.check(f"577-test family: {species} rows (tex L32-34, L253-258)",
                got == want, want, got)
    want_passes = {"Mouse": 2, "Human": 11, "Fruit fly": 25, "C. elegans": 1}
    got_passes = {s: sum(1 for r in passes if r["species"] == s)
                  for s in want_passes}
    c.check("577-test family: passes per species 2/11/25/1 (tex L253-258)",
            got_passes == want_passes, want_passes, got_passes)
    headlines = [
        ("L6b glutamatergic neuron of the primary motor cortex",
         0.020, 7.30e-05, 0.00421),
        ("oligodendrocyte", 0.017, 0.000109, 0.00450),
        ("oligodendrocyte precursor cell", -0.012, 9.55e-05, 0.00424),
    ]
    for cell_type, effect, pvalue, qvalue in headlines:
        match = [r for r in rows
                 if r["species"] == "Human" and r["organ"] == "brain"
                 and r["cohort"] == "MSSM_DLPFC"
                 and r["cell_type"] == cell_type]
        label = f"headline MSSM {cell_type} (tex L255)"
        if len(match) != 1:
            c.check(label, False, "exactly 1 MSSM row",
                    f"{len(match)} rows")
            continue
        row = match[0]
        ok = (close(f(row, "effect"), effect, rtol=0.0, atol=0.001)
              and close(f(row, "pvalue"), pvalue)
              and close(f(row, "q_pooled_mature_bh"), qvalue))
        c.check(label, ok,
                f"effect {effect:+.3f}/yr, p {pvalue:.2e}, q {qvalue:.5f}",
                f"effect {f(row, 'effect'):+.6f}/yr, "
                f"p {f(row, 'pvalue'):.2e}, "
                f"q {f(row, 'q_pooled_mature_bh'):.5f}")


def check_p1m_and_level0(c):
    rows = read_rows("followup-mature-p1m-genes.csv")
    c.check("Cleaned mature-to-old signature: gene count (tex L328-335)",
            len(rows) == 1914, 1914, len(rows))
    rows = read_rows("followup-mature-hierarchy-level0.csv")
    c.check("Hierarchy per-cell-type level: unit count (tex L354-367)",
            len(rows) == 311, 311, len(rows))


def check_propeller(c):
    rows = read_rows("followup-mature-propeller-full-577.csv")
    c.check("Propeller full-577: row count (tex L258)",
            len(rows) == 577, 577, len(rows))
    passes = sum(1 for r in rows
                 if str(r["propeller_pass"]).strip().lower() in ("true", "1"))
    c.check("Propeller full-577: propeller passes (tex L258)",
            passes == 68, 68, passes)
    agree = sum(1 for r in rows
                if str(r["sign_agree"]).strip().lower() in ("true", "1"))
    c.check("Propeller full-577: sign agreement vs scan (tex L258)",
            agree == 478, 478, agree)


def check_level3(c):
    summary = read_rows("followup-mature-matched-p1m-pathways-summary.csv")
    all_rows = [r for r in summary if r["set"] == "all"]
    if len(all_rows) != 1:
        c.check("Pathway verdicts (tex L364)", False, "1 'all' summary row",
                f"{len(all_rows)} rows")
        return
    row = all_rows[0]
    got = (int(row["n_agree"]), int(row["n_disagree"]),
           int(row["n_unclear"]), int(row["n_testable_rows"]))
    c.check("Pathway verdicts 0 agree / 0 disagree / 1,423 unclear of "
            "1,423 (tex L364, L717)",
            got == (0, 0, 1423, 1423), "0 / 0 / 1423 of 1423",
            f"{got[0]} / {got[1]} / {got[2]} of {got[3]}")

    matched = read_rows("followup-mature-matched-p1m.csv")
    for arm, want in (("floored", 0.391), ("unfloored", 0.388)):
        sub = [r for r in matched if r["arm"] == arm
               and r["sign_agreement_fraction"] != ""]
        num = sum(f(r, "sign_agreement_fraction")
                  * int(r["n_human_genes_tested"]) for r in sub)
        den = sum(int(r["n_human_genes_tested"]) for r in sub)
        got = num / den if den else float("nan")
        c.check(f"Matched-gene pooled sign agreement, {arm} arm "
                f"(tex L364, L715)",
                abs(got - want) < 5e-4, f"{want:.3f} (over {den} pair-gene "
                f"rows)", f"{got:.6f} (over {den} pair-gene rows)")

    pw = read_rows("followup-mature-matched-p1m-pathways.csv")
    testable = [r for r in pw
                if str(r["testable"]).strip().lower() == "true"]
    agree = sum(1 for r in testable
                if (f(r, "mouse_mean_log2FC") > 0)
                == (f(r, "human_mean_slope") > 0))
    mouse_up = sum(1 for r in testable
                   if f(r, "mouse_mean_log2FC") > 0) / len(testable)
    human_up = sum(1 for r in testable
                   if f(r, "human_mean_slope") > 0) / len(testable)
    expected_share = mouse_up * human_up + (1 - mouse_up) * (1 - human_up)
    got_share = agree / len(testable)
    ok = (agree == 280 and len(testable) == 1423
          and abs(got_share - 0.197) < 0.001
          and abs(expected_share - 0.386) < 0.001)
    c.check("Pathway direction count 280/1,423 = 19.7% vs 38.6% expected "
            "under independence (tex L364, L717)",
            ok, "280/1423 = 19.7% vs 38.6% expected",
            f"{agree}/{len(testable)} = {100 * got_share:.1f}% vs "
            f"{100 * expected_share:.1f}% expected")


def main():
    c = Checker()
    check_composition(c)
    check_p1m_and_level0(c)
    check_propeller(c)
    check_level3(c)
    return c.finish()


if __name__ == "__main__":
    sys.exit(main())
