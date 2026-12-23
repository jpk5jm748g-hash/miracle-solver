#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
bash code/run_verification_r12.sh
python code/verify_r13_parity_exact.py
printf 'R13 PASS: complete inherited R1-R12 checks and exact parity-Weyl quartic escape plus qutrit SIC. Universal all-d SIC NOT CLOSED.\n'
