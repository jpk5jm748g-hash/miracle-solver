# Fermion Sign Problem — R20 cumulative slim archive

Authority: 154 A4 pages (144 R19 pages + 10 R20 pages). Historical source, code and results are retained; only the latest full authority PDF is included. See STATUS.md and AUDIT_R20.md for exact scopes and open gates.

## Reproduce the new numerical checks
From this archive root, run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r20.py` (Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 in the actual run). It writes `code/r20_results.json`; the recorded outputs are under `results/`. This script uses exhaustive finite-instance counting, not the imported Chen–Liu FPRAS.

Compile the new proof using `cd source; pdflatex -interaction=nonstopmode -halt-on-error r20_supplement.tex` twice. Historical source files and figures remain under `source/` and `figures/`. The authority was created by merging the preserved R19 authority pages and the new proof. The prior historical source can be rebuilt using the respective earlier README files.

## Integrity
Run `sha256sum -c SHA256SUMS.txt` from the archive root. The manifest covers every file other than itself.

No new external specialist solver was used. Historical GitHub records are retained. Ordinary fixed nonzero doping, general relative counting and the full two-coordinate inner kernel remain OPEN.
