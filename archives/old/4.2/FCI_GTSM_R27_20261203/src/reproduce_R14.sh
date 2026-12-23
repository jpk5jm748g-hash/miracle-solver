#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash src/reproduce_R13.sh
printf '%s\n' '>>> python src/certify_R14_three_interfaces.py'
python src/certify_R14_three_interfaces.py
printf '%s\n' 'PASS 19/19 verification commands, R01--R14'
