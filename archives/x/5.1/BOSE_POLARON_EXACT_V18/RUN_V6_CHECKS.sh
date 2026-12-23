#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python code/v5_resonance.py
python code/v5_verify_lattice.py
python code/v5_experiment_scales.py
python code/v6_verify_trimer.py
if [[ "${1:-}" == "--mc" ]]; then python code/v6_continuum_poisson.py; fi
