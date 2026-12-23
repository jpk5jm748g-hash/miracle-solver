#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python r09_exact_gate.py
python r09_common.py
python r09_decoder.py
for i in $(seq 1 12); do python r09_qnd.py "$i" 12 3 .5 5; done
python r09_qnd.py 1 18 4 .5 5
python r09_system.py
python r09_thermal.py
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R09.tex
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R09.tex
