#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python -u code/verify_r32.py
