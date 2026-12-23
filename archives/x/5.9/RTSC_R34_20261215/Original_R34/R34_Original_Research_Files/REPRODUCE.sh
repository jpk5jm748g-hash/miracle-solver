#!/usr/bin/env bash
# Rebuild the ONLY integrated article and rerun source/layout/selected science checks.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p assets
python src/r33_exact_flux_validate.py
python src/r33_minimax_figure.py
python src/r32_transition_bounds.py
(
  cd src
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=../assets -jobname=atlas_pages device_circuit_atlas.tex
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=.. paper.tex
)
python audit/R34_full_static_audit.py
python audit/R34_independent_validation.py
