#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p results figures
python src/certify_R11_local_trace.py
python src/certify_R10_twist_triplet.py
python src/certify_R09_crossing.py
python src/certify_R09_thermodynamic_inputs.py
python src/test_all.py
python src/test_flux_rank.py
python src/test_R04_rational_matrix.py
python src/certify_exact_bareiss.py --out results/certified_exact_bareiss.json
python src/certify_inertia.py --dps 90 --out results/certified_inertia_2x3.json
python src/certify_quartet_exact.py --out results/certified_quartet_exact.json
python src/certify_disorder_sharp.py --out results/certified_disorder_refined.json
python src/certify_pi_flux_exact.py --out results/certified_pi_flux_exact.json
python src/certify_R03_disorder.py --out results/certified_R03_disorder.json
python src/certify_R04_parity_flow.py --out results/certified_R04_parity_flow.json
python src/certify_R05_inversion_pinch.py --out results/certified_R05_inversion_pinch.json
python src/certify_R06_R07.py
python src/test_R06_R07_numeric.py
python src/ed_fci.py --Lx 2 --Ly 3 --N 2 --U 2 --V 1 --grid 3 --out results/ed_2x3.json
python src/ed_fci.py --Lx 3 --Ly 3 --N 3 --U 2 --V 1 --grid 3 --out results/ed_3x3.json
python src/local_diagnostics.py
python src/make_figures.py
python src/make_R03_figure.py
python src/make_R04_figure.py
latexmk -pdf -interaction=nonstopmode -halt-on-error Main.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error Supplement.tex
