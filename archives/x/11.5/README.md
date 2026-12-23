# IFQI R07 SLIM CUMULATIVE
13 December 2026 KST. English cumulative manuscript and reproducible mathematical verification package.

- `main.pdf`, `main.tex`, `r07_appendix.tex`: 58 A4 pages, R01–R07 full cumulative paper. R07 appendix is an included source file required for compilation.
- `verify_r07.py`, `r07_results.json`, `r07_run.log`: exact Fraction checks for peak-capped local FI, outgoing Maxwell analytic location bounds, non-Markov echo, frame-dose tail.
- `blueprint_r07.pdf`, `r07_blueprint.py`: new qualification-control design; prior R05 optical ring and R06 acquisition blueprints and angle schedule retained.
- `STATUS.md`: scope audit and remaining physical/theoretical obligations. Prior audits, R06 manifest and README archived.
- `r07_basis_hash.log`, `r07_basis_replay.log`, `r07_latex_compile.log`: actual basis integrity, replays and compile logs.

## Reproduce in a scratch copy
```
sha256sum -c SHA256SUMS.txt
python replay_r02.py
python replay_r03.py
python replay_r04.py
python verify_r05.py
python verify_r06.py
python verify_r07.py
python r07_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
The previous raw data and certificates remain; previous ZIPs and duplicate older manuscript PDFs are not nested. Python dependencies in requirements.txt, runtime recorded in results JSON. Recompiled PDF hashes may differ with timestamps and TeX versions. This is local theoretical work, not an experimental record. No external professional solver or repository modification.
