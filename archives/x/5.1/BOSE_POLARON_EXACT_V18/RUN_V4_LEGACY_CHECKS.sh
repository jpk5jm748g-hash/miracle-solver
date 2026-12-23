#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
mkdir -p verification/recheck
printf 'Starting Bose Polaron V4 standalone exact certificates\n'
python code/verify_exact.py | tee verification/recheck/exact_lattice.log
python code/verify_scattering.py | tee verification/recheck/exact_scattering.log
printf 'Starting independent whole-spectral decomposition\n'
OPENBLAS_NUM_THREADS=1 python code/make_v4_figures.py | tee verification/recheck/full_spectral.log
printf 'Starting finite-P=0 quantum worldline check\n'
OPENBLAS_NUM_THREADS=1 python code/feynman_kac_mc.py | tee verification/recheck/feynman_kac.log
printf 'Replaying V1-V3 nonperturbative checks\n'
cd "$ROOT/verification/v1_v3"
python certify_fourth_rf.py > ../recheck/v3_fourth.log
python independent_fourth_galerkin.py > ../recheck/v3_fourth_galerkin.log
python certify_energy.py trial_coefficients.json > ../recheck/v3_energy.log
python certify_third_rf.py > ../recheck/v3_third.log
python certify_rf_moments.py > ../recheck/v3_second.log
python certify_residue.py trial_coefficients.json > ../recheck/v3_residue.log
python independent_mpmath_fourth.py > ../recheck/v3_mp_fourth.log
printf 'V1-V4 certificate checks COMPLETE\n'
