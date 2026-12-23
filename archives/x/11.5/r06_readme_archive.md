# Interaction-Free Quantum Imaging — R06 SLIM CUMULATIVE
12 December 2026 KST. English cumulative manuscript and reproducible theory / simulation package.

- `main.pdf`, `main.tex`: R01–R06 cumulative manuscript (50 A4 pages). The R06 section is incorporated directly in main.tex.
- `blueprint_r05.pdf`, `r05_angle_schedule.csv`: original optical ring concept and control schedule.
- `blueprint_r06.pdf`, `r06_blueprint.py`: sequential acquisition controller concept and vector source.
- `verify_r06.py`, `r06_results.json`, `r06_run.log`: adaptive FI, Fock cutoff, rational binomial certificate and finite dictionary diagnostics.
- `r06_scan_data.npz`, `r06_scan.pdf`: seeded synthetic scan, raw arrays and plot.
- `STATUS.md`: current proof scope and outstanding physical obligations; earlier audits retained.
- `r06_basis_hash.log`, `r06_basis_replay.log`: actual prior-version integrity and replay logs.

## Reproduce
Verify archive before generating outputs. Run in a scratch copy if preserving original hashes.
```
sha256sum -c SHA256SUMS.txt
python replay_r02.py
python replay_r03.py
python replay_r04.py
python verify_r05.py
python verify_r06.py
python r06_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
Python packages in requirements.txt; runtime versions recorded in r06_results.json. PDF byte hashes may differ across renderers or TeX environments. The final archive retains raw witnesses and logs, not older ZIPs or duplicate older manuscript PDFs. No external solver or physical experiment used in R06.
