#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python r10_graph.py
python r10_star.py
python r10_bounds.py
python r10_qnd_blocks.py
python r10_transformer.py
for tone in $(seq 1 12); do python r10_qnd_fast.py "$tone" 26 5 0.5 5; done
python r10_qnd_fast.py 1 26 5 0.25 5
python r10_summarize.py
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R10.tex
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R10.tex
