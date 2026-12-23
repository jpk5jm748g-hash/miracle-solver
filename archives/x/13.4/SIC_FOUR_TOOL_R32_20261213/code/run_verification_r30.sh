#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_r30.py
python code/verify_r30_sectors.py
