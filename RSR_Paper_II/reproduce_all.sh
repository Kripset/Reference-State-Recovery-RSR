#!/usr/bin/env bash
# Reproduce every table and figure of Paper 2 that this folder covers.
# Usage: bash reproduce_all.sh [MEDS_DIR] [RESULTS_DIR]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
MEDS="$(realpath "${1:-$ROOT/data/meds}")"
RES="$(realpath -m "${2:-$ROOT/results}")"
[ -f "$MEDS/data/train/0.parquet" ] || python "$ROOT/data/get_mimic_demo_meds.py" "$MEDS"
mkdir -p "$RES"/{sepsis,aki_thyroid,troponin,ca125}

echo "== sepsis";   cd "$ROOT/clinical/sepsis"
python sepsis_test.py "$MEDS" "$RES/sepsis"
python sepsis_simulation.py "$RES/sepsis/sepsis_per_stay.csv" "$RES/sepsis/sepsis_simulation.csv"
python sepsis_summary_tables.py "$MEDS" "$RES/sepsis"
python figure3_sepsis_routes.py "$RES/sepsis/routes_summary.csv" "$RES/sepsis/figure3.png"

echo "== AKI and thyroid"; cd "$ROOT/clinical/aki_thyroid"
python flaw_tests.py "$MEDS" "$RES/aki_thyroid"
python aki_routes.py "$MEDS" "$RES/aki_thyroid"
python aki_pooled_routes.py "$RES/aki_thyroid"

echo "== troponin"; cd "$ROOT/clinical/troponin"
python troponin_analysis.py "$MEDS" "$RES/troponin"
rm -rf "$RES/troponin/.cache"

echo "== CA-125";   cd "$ROOT/clinical/ca125"
python run_routes.py "$RES/ca125"
python ca125_tables.py "$RES/ca125"
python figure5_ca125_sensitivity.py "$RES/ca125/ca125_sensitivity.csv" "$RES/ca125/figure5.png"

echo "== simulations"; cd "$ROOT/simulations"; mkdir -p out
python experiments.py out; python experiments2.py out; python experiments3.py out
python exp4.py out; python exp5.py; python exp6.py; python exp7.py; python mono.py; python exp14.py
python figure_s3_decision_flow.py
python exp8.py; python exp8b.py; python exp9.py; python exp9b.py; python exp9c.py
python exp10.py; python exp11.py; python exp12.py; python exp13.py
python exp16.py; python example.py
rm -rf "$RES/simulations"; mkdir -p "$RES/simulations"
mv out/* "$RES/simulations/"; mv results16.json example_results.json worked_example.png "$RES/simulations/"
echo "done: $RES"
