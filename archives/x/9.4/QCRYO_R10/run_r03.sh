#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in continuum_bounds robust_filter continuous_readout gate_physical_model gate_midpoint system_ledger r03_figures; do
  python "$s.py"
done
