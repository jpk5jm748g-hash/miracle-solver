#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 code/v17_radial_certificate.py
python3 code/v17_static_constants.py
python3 - <<'PY'
import json
with open('verification/v17/trimer_input.txt','w') as f:
    for r in json.load(open('verification/v11/trimer_trial.json')):
        print(*(r[k] for k in ['a','b','d','coef']),file=f)
PY
bin=$(mktemp)
trap 'rm -f "$bin"' EXIT
g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off code/v17_trimer_residual.cpp -o "$bin"
"$bin" < verification/v17/trimer_input.txt
