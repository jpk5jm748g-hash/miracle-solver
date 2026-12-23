#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification.sh
python code/verify_r5_exact.py
python code/verify_r6_d6_interval.py
python code/verify_r7_cubic.py
printf 'R7 cumulative exact checks PASS. Universal existence remains NOT CLOSED.\n'
