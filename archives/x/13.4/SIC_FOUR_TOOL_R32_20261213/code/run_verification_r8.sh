#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r7.sh
python code/verify_r8_exact.py
printf 'R8 PASS: all R1-R7 regressions; Haar S4; d=2,3 two-design; d=2 eight phase skeletons; d=3 16+81+1296 exhaustive cyclotomic phases. Universal SIC remains NOT CLOSED.\n'
