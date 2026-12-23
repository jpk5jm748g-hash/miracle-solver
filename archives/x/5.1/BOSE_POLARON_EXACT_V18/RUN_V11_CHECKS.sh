#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
python code/v11_trimer_verify.py
python code/v11_continuum_real_time.py
python code/v11_realtime_crosscheck.py
python code/v11_loss_data.py
