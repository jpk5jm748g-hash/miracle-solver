#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r15.sh
python code/verify_r16_exact.py
printf '%s\n' 'R16 PASS: inherited R1-R15 exact tests + exact d=5 rational-Cayley escape; universal SIC NOT CLOSED.'
