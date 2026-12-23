#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r8.sh
python code/verify_r9_exact.py
printf 'R9 PASS: all R1-R8 inherited exact tests; algebraic symbolic normalization; new exact d=4 N=2,4 exhaustive phase grids. Universal SIC existence remains NOT CLOSED.\n'
