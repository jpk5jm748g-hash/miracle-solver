#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python verify_r06.py
python verify_records_r06.py
python certify_r06.py
python certify_precision_r06.py
