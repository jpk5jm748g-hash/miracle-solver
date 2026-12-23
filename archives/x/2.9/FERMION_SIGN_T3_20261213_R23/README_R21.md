# Fermion Sign Problem — R21 cumulative slim archive

Authority: 163 A4 pages (154 R20 pages + 9 R21 pages). Only the latest full authority PDF is retained. Historical source, code, results and external-run records are preserved. See `STATUS.md` and `AUDIT_R21.md` for precise scopes.

## Reproduce
From archive root:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r21.py
```
It writes `code/verify_r21.json`. Recorded JSON and stdout under `results/`. Actual Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. The finite reference implementation verifies the identities; the proof gives the analytic resource bound. This is not a production large-scale sampler or interval-verification run.

Build new English proof with `cd source; pdflatex -interaction=nonstopmode -halt-on-error r21_supplement.tex` twice. Historical source and figures remain in their folders. The current authority merges the manifest-verified R20 PDF and the new compiled R21 proof. The prior sources can be rebuilt according to historical README files.

## Integrity
Run `sha256sum -c SHA256SUMS.txt` from archive root. Manifest covers every file except itself. See audit for parent PDF binary difference and identical text/renders. No new external specialist solver or Deepnote was used.
