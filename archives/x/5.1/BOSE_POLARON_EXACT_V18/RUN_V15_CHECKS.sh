#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
python code/v15_capacity_bounds.py
python code/v15_ims_check.py
python code/v15_condensed_mobile.py
