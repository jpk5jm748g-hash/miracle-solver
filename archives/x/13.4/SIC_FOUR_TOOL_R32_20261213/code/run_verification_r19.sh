#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_r19_d6_local.py
python code/verify_r19_refined_exact.py
python - <<'PY'
import sys,json
from pathlib import Path
sys.path.insert(0,'code')
from verify_r19_projections import exact_regression
actual=[exact_regression(d) for d in range(2,33)]
assert actual==json.loads(Path('certificates/r19_structure_exact.json').read_text())
print('PASS: exact d=2,...,32 structure and height records')
PY
