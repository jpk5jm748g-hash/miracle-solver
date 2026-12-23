#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
python code/v14_static_bounds.py
python code/v14_thermal_normal.py
python code/v14_momentum_thermal.py
python code/v14_pulse_design.py
