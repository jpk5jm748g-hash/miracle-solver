#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash src/reproduce_R15.sh
python src/certify_R16_momentum_blocks.py
python src/diagnose_R16_static.py
printf '%s\n' 'PASS R01-R16: 22/22 cumulative executable verification commands'
