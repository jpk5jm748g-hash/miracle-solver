# APMM V8 — Slim cumulative reproducibility package

Authoritative English A4 manuscript: `APMM_V8.pdf` and complete `APMM_V8.tex`. Historical V1–V7 proofs, figures, raw computational data and scripts retained. Previous authority PDF/TeX replaced by cumulative manuscript; historical V7 ledger and checksums are archived in `data/`.

## Reproduce new work
From the package root using Python and the pinned local requirements (`requirements_v8.txt`):

```sh
sha256sum -c SHA256SUMS
# Use archived exact-decimal design; optimization is optional, not a proof premise.
OPENBLAS_NUM_THREADS=1 python code/v8_spectral.py
OPENBLAS_NUM_THREADS=1 python code/v8_physical.py
python code/v8_geometry.py
python code/v8_check.py
# Optional: regenerate candidate design (may differ; must reverify before use)
# OPENBLAS_NUM_THREADS=1 python code/v8_prolate_design.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V8.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V8.tex
```

Check archived hashes *before* rerunning; regenerating output/log files can change bytes. The fixed proposal and exact certificate are separate. Local versions: `data/v8_environment.json`; the interval checks use mpmath.iv, not a formal proof assistant. Numerical proposal/renewal optimization uses SciPy, not an external specialized solver.

External quantum chemistry: public standard solver run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46618652480; commit a07cc2f11e03ee1c5aeb7f7d141869b44ccda246, job 142542266120, SUCCESS. `code/v8_pyscf_h3_modes.py` reproduces the workflow's Python; use CPython 3.11, PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1 and two BLAS/OpenMP threads. Only external execution is claimed for this reproducer; local scripts consume retrieved output. `data/v8_github_h3_modes.log` is selected transcribed JSON output, not a byte-for-byte full raw log. Earlier V6/V7 external runs are retained. No unpublished research content was uploaded to public repo.

Read STATUS.md for exact theorems vs executed finite-model calculations vs physical obligations. The clamped positive odd gap is closed, not the entire manufacture problem. Physical 100% performance is not claimed.
