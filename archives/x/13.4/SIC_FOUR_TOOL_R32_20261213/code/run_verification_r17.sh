#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r16.sh
python code/verify_r17_exact.py
printf '%s\n' 'R17 PASS: full 12-phase Hessian inertia (2,10,0) and 12-phase exact rational near-SIC bound 0<Delta_5<10^-40. Universal SIC existence: NOT CLOSED.'
