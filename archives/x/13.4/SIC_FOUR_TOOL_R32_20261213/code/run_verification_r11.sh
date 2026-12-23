#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r8.sh
python code/verify_r10_recheck_r9_grid_fast.py
python code/verify_r10_exact.py
python code/verify_r11_exact.py
printf 'R11 PASS: inherited exact chain, complete d4 phase grids, R10 exact coordinate update, R11 rational Cayley witness. Universal SIC remains NOT CLOSED.\n'
