#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_r20_exact_d12.py
OPENBLAS_NUM_THREADS=1 python code/verify_r20_descent.py
