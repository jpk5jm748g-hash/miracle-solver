#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Default: new R17 tests only. Optional --all performs the inherited R01--R16 replay.
if [[ "${1:-}" == --all ]]; then bash src/reproduce_R16.sh; fi
python src/certify_R17_half_flux.py
python src/certify_R17_inversion.py
printf '%s\n' 'PASS: R17 exact half-flux comparisons and inversion identities'
