# QOT–GTSM R09 cumulative research package
2026-12-13 KST. English cumulative paper, R01–R09. All previous model proofs, source files, calculation outputs and blueprint drawings retained. No nested historical ZIP.

- manuscript.pdf / manuscript.tex, r02_extensions.tex through r09_extensions.tex: cumulative manuscript.
- blueprint_r06.pdf through blueprint_r09.pdf and generators: circuit, thermal and nominal dimensioned candidate drawings. No validated 3D FEM/CAD.
- verify.py, verify_r02.py through verify_r09.py, verify_r08_aux.py and results*.json: exact model certificates and explicitly numerical engineering calculations.
- STATUS.md, DEVICE_ACCEPTANCE.md, VERIFICATION.log, historical records, replay logs, SHA256SUMS.txt.

Reproduce in a scratch copy:
```
sha256sum -c SHA256SUMS.txt
python verify.py
for n in 02 03 04 05 06 07 08 09; do python verify_r${n}.py; done
python verify_r08.py --warm
python verify_r08_aux.py
python blueprint_r09.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Repeat compilation if cross-reference rerun warnings remain. Python 3.13.5, SymPy 1.14.0, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. PDF timestamps may differ; 11 result JSONs reproduced byte-for-byte in current environment. Scope: effective-model research, no external professional solver execution, no experimental measurements or actual 3D device certification. Four broader obligations remain open.
