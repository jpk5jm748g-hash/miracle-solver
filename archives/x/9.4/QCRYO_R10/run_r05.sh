#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python r05_exact.py
python r05_photon.py
python r05_photon.py --refine
python r05_interfaces.py
