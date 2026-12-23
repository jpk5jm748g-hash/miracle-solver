#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python r07_gate.py 8 2 4 .1
python r07_gate.py 10 3 5 .05
python r07_readout.py 1 18 4 .2
python r07_filter.py
python r07_spectral.py
python r07_thermal.py
