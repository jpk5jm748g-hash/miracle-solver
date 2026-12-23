# QMOT V6 — Four-geometry quantum microwave-to-optical transduction
Han Jae Jun, Chungnam National University. 1 December 2026 KST.

The single cumulative A4 authority manuscript is `manuscript.pdf` (50 pages); `manuscript.tex` is its LaTeX source. V1–V5 proofs, prior code, certificates and schematics are preserved, with no obsolete manuscript PDFs in this slim archive. V6 adds a time-dependent cut/noise converse, sharp stored-swap optimum, joint logarithmic band-noise converse, simultaneous finite-sector phase controllability and exact hard-cutoff pump fidelity, an annular nonlinear thermal model and closed PEC axial-family audit. These are model theorems, not a fabricated-device claim. V6 source figure-data fitting uses seven authenticated published points.

## Reproduction
```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
python code/verify_v6.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Earlier checks: `python code/verify.py`, `python code/verify_v2.py`, `python code/verify_v3.py`, `python code/verify_v4.py`, `python code/verify_v5.py`. Optional device-model QuTiP script: `python -m pip install -r requirements-qutip.txt; python code/qutip_verify.py` (not executed in V6). The V6 local results/log and certificate are in `data/`. The source-point CSV is transcribed from the actual authenticated workbook worksheet emitted by GitHub, not digitized visually or simulated. The fit assumes independent Gaussian weighting for a diagnostic only.

## External solver and published source data
`data/github_solver_status_v6.json` and `data/github_solver_log_excerpt_v6.txt` record the actual successful public GitHub runs 46528969318 and 46529184593, pinned QuTiP 5.2.2, workbook hashes and source-sheet provenance. The final public workflow copy is `code/github_public_workflow_v6.yml`. Draft PR 101 was opened only to trigger an observable run; no merge, private research upload or paid compute was requested. The solver smoke test is not verification of new V6 theorems or a device-specific full-wave result. The Zhao figure workbook integrity failure is closed for two files, and seven cooling data points are independently fitted. Original measurement shots, full complex spectrum fit and real-device tomography remain open.

`STATUS.txt` distinguishes exact results, limiting constructions, numerical tests, external runs, and open obligations. Rebuilding outputs may change hashes. The actual V5 input ZIP SHA-256 and verification status are recorded there.
