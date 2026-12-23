#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
g++ -O3 -std=c++17 -ffp-contract=off -fno-fast-math certify_dual_r08.cpp -o /tmp/qtur_dual_r08
/tmp/qtur_dual_r08 .03443475 150000 > certificate_dual_r08.json
/tmp/qtur_dual_r08 .03443000 150000 full_reset > certificate_full_reset_r08.json
python audit_dual_r08.py
python audit_point_envelope_r08.py /tmp/qtur_dual_r08
python certify_witness_r08.py
python verify_recorder_r08.py
python certify_recorder_r08.py
python audit_recorder_bound_r08.py
python plot_r08_blueprint.py
