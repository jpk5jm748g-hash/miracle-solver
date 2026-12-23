#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python r06_gap.py
python r06_loss.py
python r06_dressed.py
python r06_budget.py
python r06_bridge.py 100 8 3 17
python r06_bridge.py 100 10 4 33
python r06_bridge.py 20 8 3 17
python r06_figures.py
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error QCRYO_R06.tex
