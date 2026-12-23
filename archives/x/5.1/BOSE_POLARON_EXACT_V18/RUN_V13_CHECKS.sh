#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
python code/v13_trimer_lower.py
python code/v13_complex_windows.py
