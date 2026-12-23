#!/bin/sh
set -eu
cd "$(dirname "$0")"
python verify_r07.py
python audit_finite_bank_r07.py
python calibrated_r07.py
python certify_r07.py
python certify_precision_witness_r07.py
python certify_calibrated_r07.py
