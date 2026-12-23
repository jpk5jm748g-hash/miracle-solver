#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python code/v16_exact_bounds.py
python code/v16_hard_sphere_mc.py
