#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python blueprint.py
python run_model.py > run.log 2>&1
python ci_check.py > ci.log 2>&1
python corrected_gate.py > corrected.log 2>&1
python snapshot_gate.py > snapshot.log 2>&1
python extended_snapshot.py > extended.log 2>&1
python verify_qec.py > qec.log 2>&1
python verified_cat.py > cat.log 2>&1
python spin_drive.py > spin.log 2>&1
python generate_netlist.py > netlist.log 2>&1
python final_figures.py > final_figures.log 2>&1
python audit_checks.py
python build.py
