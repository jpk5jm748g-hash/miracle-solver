#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python code/kramers_soc_verify.py > results/kramers_soc_stdout.txt
python code/broken_symmetry_two_slice.py > results/broken_symmetry_stdout.txt
python code/soc_gauge_holonomy_verify.py > results/soc_gauge_stdout.txt
python code/soc_langevin_2slice.py > results/soc_langevin_stdout.txt
python code/make_soc_wilson.py > results/soc_figure_stdout.txt
python code/two_slice_convexity.py > results/regression_two_slice_convexity.txt
python code/repulsive_duhamel_verification.py > results/regression_repulsive_duhamel_verification.txt
python code/torus_3d_repulsive_verify.py > results/regression_torus_3d_repulsive_verify.txt
(cd source && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex > ../results/latex_compile1.log && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex > ../results/latex_compile2.log)
echo 'NOVEMBER 19 VERIFICATION AND CUMULATIVE LATEX BUILD PASSED'
