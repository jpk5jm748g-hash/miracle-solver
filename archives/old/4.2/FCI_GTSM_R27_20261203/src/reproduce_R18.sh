#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS="${FCI_BLAS_THREADS:-2}"
export OMP_NUM_THREADS="$OPENBLAS_NUM_THREADS"
python src/certify_R16_momentum_blocks.py
python src/certify_R18_corners.py
python src/certify_R18_curvature.py
