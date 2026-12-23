#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r8.sh
python code/verify_r10_recheck_r9_grid_fast.py
python code/verify_r10_exact.py
printf 'R10 PASS: inherited R1-R8 exact tests, R9 full exact grids N=2/4, R10 algebraic one-coordinate theorem witness. Universal SIC existence NOT CLOSED.\n'
