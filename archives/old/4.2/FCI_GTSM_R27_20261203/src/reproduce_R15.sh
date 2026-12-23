#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash src/reproduce_R14.sh
python src/certify_R15_robust_interfaces.py
printf '%s\n' 'PASS R01-R15: 20/20 cumulative certificate commands'
