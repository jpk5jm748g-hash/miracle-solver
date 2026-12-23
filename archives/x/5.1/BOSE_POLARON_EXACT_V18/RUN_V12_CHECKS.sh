#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS.txt
python code/v12_energy_bound.py
python code/v12_trimer_lower.py
python code/v12_public_atoms.py
