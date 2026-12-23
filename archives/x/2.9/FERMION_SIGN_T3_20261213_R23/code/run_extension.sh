#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1
python code/verify_hole_down_3d.py --output results/hole_down_3d_verification.json
python code/plot_hole_down.py
(cd source && latexmk -pdf -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex)
