#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r11.sh
python code/verify_r12_exact.py
printf 'R12 PASS: all prior exact checks and new all-16-coefficient Q(i,sqrt5) certificate. Universal SIC NOT CLOSED.\n'
