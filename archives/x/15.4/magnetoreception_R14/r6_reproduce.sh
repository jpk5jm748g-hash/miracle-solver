#!/usr/bin/env bash
set -euo pipefail
# Run from this archive directory. Check snapshot hashes before regenerating.
# Prior R5 spin benchmarks are preserved; this reruns R6 and the corrected behavior audit.
python r4_behavior.py > r4_behavior.log
python r4_figures.py
python r6_behavior_audit.py > r6_behavior_audit.log
python r6_trajectories.py --samples 128 --start 6132800 --workers 4 > r6_full.log
cp r6_full_trajectories.csv r6_full_pilot.csv
cp r6_full_trajectories.json r6_full_pilot.json
python r6_trajectories.py --samples 384 --start 6132928 --workers 4 > r6_full_extend.log
python r6_trajectories.py --samples 512 --start 6132800 --workers 4 --reduced > r6_reduced.log
python r6_certificates.py > r6_certificates.log
python r6_summarize.py > r6_combined.log
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
