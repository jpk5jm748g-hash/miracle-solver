# QMOT V9 cumulative research package

Single English A4 manuscript, preserving V1--V8 proof sections, code, public experimental figure data, historical certificates and external solver records. V9 adds exact logical shareability, a pump-depletion converse with validated near-optimal fixed pulse, intrinsic-loss spectral-area converse, additional candidate designs, material participation bounds, and energy-constrained arbitrary-channel qualification. No universal physical 100% claim.

## Reproduce
From this directory (local standard Python arithmetic):
```
sha256sum -c SHA256SUMS.txt
python code/design_v9.py
OPENBLAS_NUM_THREADS=1 python code/verify_v9.py
python code/certify_pump_v9.py
OPENBLAS_NUM_THREADS=1 python code/validate_damped_trial_v9.py
OPENBLAS_NUM_THREADS=1 python code/parallel_v9.py
python code/check_v9_analytic.py
pdflatex manuscript.tex
pdflatex manuscript.tex
```
Dependencies in `requirements.txt`. Fixed design certificates are exact rational; proposal search is floating. The validated pulse certificate relies on stated IEEE754 binary64 rounding and the trace contraction proof in the manuscript. External professional solver workflow is GitHub only: `code/github_public_workflow_v9.yml`, exact Git blob hash in `data/github_solver_status_v9.json`. The final run was cancelled during dependency installation; no new Maxwell result. Prior verified runs and logs remain in `data/`. Functional circuit and benchmark geometry drawings in `figures/` are not manufacturing masks. See `STATUS.txt` and `data/channel_certificate_v9.json` for closure scope. Historical manifests refer to historical payloads, not modified current files.
