#!/usr/bin/env bash
# Reproduce the six figures and the simulation numbers of the reconstruction horizon note. No data needed.
# Usage: bash reproduce_all.sh   (writes simulations/out/)
set -euo pipefail
cd "$(cd "$(dirname "$0")" && pwd)/simulations"; mkdir -p out
python run_horizon.py out      # Figures 1 and 3, horizon numbers (Section 4)
python exp6.py                 # Figure 2
python exp5.py                 # Figure 4 (trajectory) and its numbers
python exp4.py out             # Figures 5 and 6 (worked case, singular values)
echo "done: $(pwd)/out"
