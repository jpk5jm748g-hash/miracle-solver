#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python r04_bus.py
python r04_receiver.py
python r04_gate.py
python r04_system.py
python r04_photons.py
