#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p results
commands=(
  'python src/test_all.py'
  'python src/test_flux_rank.py'
  'python src/test_R04_rational_matrix.py'
  'python src/certify_exact_bareiss.py --out results/certified_exact_bareiss.json'
  'python src/certify_inertia.py --dps 90 --out results/certified_inertia_2x3.json'
  'python src/certify_quartet_exact.py --out results/certified_quartet_exact.json'
  'python src/certify_pi_flux_exact.py --out results/certified_pi_flux_exact.json'
  'python src/certify_R04_parity_flow.py --out results/certified_R04_parity_flow.json'
  'python src/certify_R05_inversion_pinch.py --out results/certified_R05_inversion_pinch.json'
  'python src/certify_R06_R07.py'
  'python src/test_R06_R07_numeric.py'
  'python src/certify_R08_fermion_stability.py'
  'python src/certify_R09_crossing.py'
  'python src/certify_R09_thermodynamic_inputs.py'
  'python src/certify_R10_twist_triplet.py'
  'python src/certify_R11_local_trace.py'
  'python src/certify_R12_spectral_filter.py'
  'python src/certify_R13_all_twist.py'
)
echo "Running ${#commands[@]} certification commands (R01--R13)"
for item in "${commands[@]}"; do
    echo ">>> $item"
    bash -c "$item" >/tmp/fci-last-verifier.log 2>&1 || { cat /tmp/fci-last-verifier.log; echo "FAIL $item"; exit 1; }
    echo "PASS $item"
done
echo "PASS ${#commands[@]}/${#commands[@]} verification commands"
