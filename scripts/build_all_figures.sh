#!/bin/bash
# Build all five Agescape main figures (figures-v3).
# Run from the repo root on Beast:  bash scripts/build_all_figures.sh
set -e
cd "$(dirname "$0")/.."
mkdir -p report/plos-one/figures-v3
python3 scripts/build_fig1_fractions.py
python3 scripts/build_fig2_concentration.py
python3 scripts/build_fig3_hierarchy.py
python3 scripts/build_fig4_drift.py
python3 scripts/build_fig5_interneuron.py
echo "---- figures-v3 ----"
ls -la report/plos-one/figures-v3/
