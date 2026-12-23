#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_r18_exact_d6.py
python code/verify_r18_cyclic_blocks.py
