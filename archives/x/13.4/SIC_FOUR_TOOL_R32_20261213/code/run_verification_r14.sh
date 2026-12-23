#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r13.sh
python code/verify_r14_two_phase.py
printf 'R14 PASS: R1-R13 inherited regressions and 80 exact cyclotomic cubic checks. Universal SIC NOT CLOSED.\n'
