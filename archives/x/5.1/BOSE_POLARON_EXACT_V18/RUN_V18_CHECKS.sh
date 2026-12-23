#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=2
python3 code/v18_trimer_proposal.py
python3 code/v18_trimer_verify.py
python3 code/v18_continuum_mass.py

python3 code/v18_verify_endpoints.py
