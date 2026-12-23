#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python r08_channelizer.py
python r08_common.py
python r08_common_600.py
python r08_lossy.py
python r08_decoder.py
python r08_gate_residual.py 10 3 5 .05
python r08_gate_residual.py 14 4 7 .1
python r08_filtered_qnd.py 1 18 4 .2
python r08_filtered_qnd.py 1 24 5 .1
python r08_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R08.tex
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R08.tex
