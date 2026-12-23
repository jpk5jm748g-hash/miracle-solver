#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r14.sh
python code/verify_r15_three_phase.py
printf '%s\n' 'R15 PASS: R1-R14 inherited exact checks; 227 R15 cyclotomic cubic traces; all 4096 d=5 sign configurations. Universal SIC NOT CLOSED.'
