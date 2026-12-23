#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python src/test_all.py
python src/certify_R06_R07.py
python src/certify_R08_fermion_stability.py
# Historical exact checks; these may take longer:
python src/certify_exact_bareiss.py --out results/certified_exact_bareiss.json
python src/certify_quartet_exact.py --out results/certified_quartet_exact.json
python src/certify_pi_flux_exact.py --out results/certified_pi_flux_exact.json
python src/certify_R04_parity_flow.py --out results/certified_R04_parity_flow.json
python src/certify_R05_inversion_pinch.py --out results/certified_R05_inversion_pinch.json
sha256sum -c SHA256SUMS.txt
