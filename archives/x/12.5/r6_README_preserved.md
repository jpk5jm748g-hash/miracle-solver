# Macroscopic Quantum Optomechanics R6 (cumulative)
Han Jae Jun — Chungnam National University. 2026-12-03 KST.

`main.pdf` is the single cumulative English A4 manuscript (69 pages, 45 sections). `main.tex` with R3–R6 extensions, result inputs and figure PDFs reproduces it. No separate supplement. R5 ZIP baseline validated (39 hash entries); inherited calculations and source sections retained. R6 introduces thermal-record compression, full-Fock selective pulse error bounds, optical count taps, interacting Fourier-cutoff removal, damped-continuum relaxation, and the separable information/work frontier. `STATUS.txt` documents precisely scoped results and open physical obligations.

## Reproduction
1. Extract into a clean directory. Run `sha256sum -c SHA256SUMS.txt` (macOS: `shasum -a 256 -c SHA256SUMS.txt`).
2. Use local Python with `requirements.txt`; run `python verify_r6.py`. The script regenerates `r6_results.json`, `r6_energy.pdf`, `r6_pulse.pdf`, with exact Fraction certificates and separate floating checks. Redirect stdout to `r6_run.log` if desired.
3. For prior calculations, run `python verify.py`, `python interval_verify.py`, `python verify_r2.py`, `python verify_r3.py`, `python verify_r4.py`, `python verify_r5.py` in a scratch copy. All six were rerun successfully for R6. Scripts overwrite plots and snapshots; preserve archived originals for hash comparison.
4. Build `pdflatex -interaction=nonstopmode -halt-on-error main.tex` three times. PDF metadata/figure bytes can differ across environments. The manifest authenticates the distributed snapshot, not a byte-identical rebuild.

## Scope
No external professional solver, GitHub execution or lab measurement in R6. Synthetic examples are not apparatus specifications. The compressed single-up bound certifies the internal rotation only; exact monitoring and outer Kerr/displacement operations are not certified hardware. The full-space Fourier theorem is for bounded nonrelativistic number-conserving interactions; uniform bath damping is a resource of the continuum relaxation theorem. QFI/work is not a dimensionless efficiency. No independent publication novelty or full formal certification is claimed. See the paper's R6 ledger.
