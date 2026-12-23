#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_r21_exact.py
