#!/usr/bin/env python3
"""Leave-one-donor-out (LODO) recompute for mouse limb-muscle mature slopes.

Rerunnable version of the ad-hoc recompute documented in
reports/followup-mature-lodo-muscle.md, which previously had no script.

Method (exactly as in the report):
  - Input is the committed donor-level table
    results/followup-mature-composition-donor-clr.csv, restricted to Mouse,
    Limb_Muscle, TMS. That subset has 12 donors at ages 18, 21, 24, and
    30 months, with no donors younger than 18 months.
  - CLR values are used exactly as stored; CLR is NOT recomputed after
    donor removal, matching scripts/run_mature_composition_complete.py
    lines 335-342.
  - Each fit is fit_row from scripts/run_mature_composition_complete.py
    (lines 60-89): OLS of clr_value on age in months plus sex_male, with
    an intercept; the age-only fallback applies if the age-plus-sex design
    is rank-deficient, and fits require at least six donors. All full and
    11-donor LODO designs are full rank with age plus sex, so no fallback
    is needed. fit_row is IMPORTED, not copied.
  - Slopes are CLR units per month despite the inherited per-year label
    (run_mature_composition_complete.py line 411).
  - Each LODO fit drops one of the 12 donors and uses the other 11, for
    the two cell types macrophage and mesenchymal stem cell.
  - Before LODO fitting, the full 12-donor slopes are validated against
    the published slopes in results/followup-mature-composition-mouse.csv
    (Mouse, Limb_Muscle, TMS rows) with absolute tolerance 1e-6, as the
    report requires. The script aborts if validation fails.

Output: results/followup-mature-lodo-muscle.csv, one row per held-out
donor, with the LODO slope and age-coefficient p-value per cell type.
Column order matches the committed file exactly.

Only committed repo files are read (the donor-CLR CSV and the
composition table used for the full-slope validation). Requires numpy,
pandas, scipy, and statsmodels (via the imported fit_row). The imported
module also imports anndata at top level for its mouse h5ad input path,
which this script never calls; if anndata is not installed, a minimal
stub module is registered so the fit_row import still works (on Beast,
where anndata is installed, this branch never runs).
"""

import argparse
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

try:
    import anndata  # noqa: F401  (only needed by the imported module's h5ad path)
except ImportError:  # pragma: no cover - minimal envs without anndata
    # See module docstring: fit_row needs only numpy/pandas/statsmodels/
    # scipy. Stub the import so `from run_mature_composition_complete
    # import fit_row` works where anndata is absent.
    sys.modules.setdefault("anndata", types.ModuleType("anndata"))

from run_mature_composition_complete import fit_row  # noqa: E402

DONOR_CLR_FILE = REPO / "results" / "followup-mature-composition-donor-clr.csv"
COMPOSITION_FILE = REPO / "results" / "followup-mature-composition-mouse.csv"
DEFAULT_OUTPUT = REPO / "results" / "followup-mature-lodo-muscle.csv"

SPECIES, ORGAN, COHORT = "Mouse", "Limb_Muscle", "TMS"
CELL_TYPES = ("macrophage", "mesenchymal stem cell")
FULL_SLOPE_TOL = 1e-6


def load_inputs(donor_clr_file):
    """Build the clr / counts / metadata frames fit_row expects."""
    donor_clr = pd.read_csv(donor_clr_file)
    sub = donor_clr[(donor_clr["species"] == SPECIES)
                     & (donor_clr["organ"] == ORGAN)
                     & (donor_clr["cohort"] == COHORT)].copy()
    if sub.empty:
        raise RuntimeError(f"No {SPECIES}/{ORGAN}/{COHORT} rows in {donor_clr_file}")
    donors = sorted(sub["donor_id"].unique())
    if len(donors) != 12:
        raise RuntimeError(f"Expected 12 limb-muscle donors, found {len(donors)}: {donors}")
    for cell_type in CELL_TYPES:
        if cell_type not in set(sub["cell_type"]):
            raise RuntimeError(f"Cell type {cell_type!r} missing from {donor_clr_file}")
    clr = sub.pivot(index="donor_id", columns="cell_type", values="clr_value")
    counts = sub.pivot(index="donor_id", columns="cell_type", values="raw_count")
    meta = (sub.drop_duplicates("donor_id")
            .set_index("donor_id")[["age", "sex_male"]]
            .rename(columns={"sex_male": "sex"}))
    # Keep a deterministic donor order (age, then donor id) matching the
    # committed CSV.
    order = sorted(donors, key=lambda d: (float(meta.loc[d, "age"]), d))
    return clr.loc[order], counts.loc[order], meta.loc[order], order


def published_full_slopes(composition_file):
    """Published full 12-donor slopes from the committed composition table."""
    comp = pd.read_csv(composition_file)
    out = {}
    for cell_type in CELL_TYPES:
        row = comp[(comp["species"] == SPECIES) & (comp["organ"] == ORGAN)
                   & (comp["cohort"] == COHORT)
                   & (comp["cell_type"] == cell_type)]
        if len(row) != 1:
            raise RuntimeError(f"Expected 1 composition row for {cell_type!r}, "
                               f"found {len(row)} in {composition_file}")
        out[cell_type] = float(row.iloc[0]["effect"])
    return out


def full_fit(clr, counts, metadata, cell_type):
    row, reason = fit_row(clr, counts, metadata, cell_type,
                          SPECIES, ORGAN, COHORT)
    if row is None:
        raise RuntimeError(f"Full fit failed for {cell_type!r}: {reason}")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--donor-clr", type=Path, default=DONOR_CLR_FILE,
                        help="committed donor-CLR CSV (default: %(default)s)")
    parser.add_argument("--composition", type=Path, default=COMPOSITION_FILE,
                        help="committed composition table for full-slope "
                             "validation (default: %(default)s)")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT,
                        help="output CSV (default: %(default)s)")
    args = parser.parse_args()

    clr, counts, metadata, donors = load_inputs(args.donor_clr)
    published = published_full_slopes(args.composition)

    # Full-donor validation (report requirement, tolerance 1e-6) before
    # any LODO fitting.
    for cell_type in CELL_TYPES:
        row = full_fit(clr, counts, metadata, cell_type)
        diff = row["effect"] - published[cell_type]
        print(f"full {cell_type}: reproduced {row['effect']:.17g}, "
              f"published {published[cell_type]:.17g}, diff {diff:.3g}")
        if abs(diff) > FULL_SLOPE_TOL:
            raise RuntimeError(
                f"Full-slope validation failed for {cell_type!r}: "
                f"|{diff:.3g}| > {FULL_SLOPE_TOL}")

    records = []
    for donor in donors:
        keep = [d for d in donors if d != donor]
        record = {"held_out_donor": donor,
                  "held_out_age": int(metadata.loc[donor, "age"])}
        for cell_type in CELL_TYPES:
            row, reason = fit_row(clr.loc[keep], counts.loc[keep], metadata,
                                  cell_type, SPECIES, ORGAN, COHORT)
            if row is None:
                raise RuntimeError(f"LODO fit failed for {cell_type!r} "
                                   f"without {donor}: {reason}")
            prefix = cell_type.replace(" ", "_")
            record[f"{prefix}_lodo_slope"] = row["effect"]
            record[f"{prefix}_lodo_pvalue"] = row["pvalue"]
        records.append(record)

    out = pd.DataFrame(records, columns=[
        "held_out_donor", "held_out_age",
        "macrophage_lodo_slope", "macrophage_lodo_pvalue",
        "mesenchymal_stem_cell_lodo_slope",
        "mesenchymal_stem_cell_lodo_pvalue",
    ])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)
    for cell_type in CELL_TYPES:
        col = f"{cell_type.replace(' ', '_')}_lodo_slope"
        print(f"LODO {cell_type}: slope range "
              f"{out[col].min():.17g} to {out[col].max():.17g} "
              f"over {len(out)} held-out donors")
    print(f"wrote {args.output} ({len(out)} rows)")


if __name__ == "__main__":
    main()
