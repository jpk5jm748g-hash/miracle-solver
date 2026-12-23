#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python code/verify_exact_d2_d3.py certificates/d2_d3_exact.json
python code/verify_exact_d4.py certificates/d4_exact.json
python code/verify_exact_d5.py certificates/d5_zauner_exact.json
python code/verify_single_defect_abelian.py certificates/one_defect_abelian_exact.json
python code/verify_exact_d8_hoggar.py certificates/d8_hoggar_exact.json
python code/verify_exact_cube_heat.py certificates/d8_heat_exact.json
python code/verify_gaussian_universal.py --max-d 12 --output certificates/gaussian_all_d_exact.json
