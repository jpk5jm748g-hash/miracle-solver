#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
python code/verify_r22_d8.py
python code/verify_r22_crt.py
