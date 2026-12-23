# QCHAOS R09 — SLIM CUMULATIVE (14 December 2026 KST)

**Rigorous Quantum Chaos, Information Scrambling and Universal Operator Growth**

English cumulative paper, 85 A4 pages. R09 adds a nonasymptotic lower-front certificate, exact time-six Floquet parity and distribution-robust finite-size errors, finite-temperature heralded recovery and perturbative channel stability, and quantitative MSS profile rigidity. The general deterministic quantum-chaos problem remains open. See STATUS.md.

## Files
- `main.pdf`, `main.tex`, `r02.tex`–`r09.tex`: full current paper and LaTeX sources.
- `code/r09_verify.py`: primary new exact arithmetic and numerical experiments.
- `code/r09_transfer_integer.py`: independent whole-matrix int64 transfer cross-check.
- `data/r09_results.json`, `data/r09_raw.npz`, `data/r09_local_run.log`, `data/r09_integer_crosscheck.json`, `data/r09_integer_crosscheck.log`: executed results, raw arrays and logs.
- `figures/r09_decoder_blueprint.pdf`, `code/r09_decoder_blueprint.py`: new nominal logical decoder blueprint and source; previous ring blueprint also preserved.
- `figures/r09_tail.pdf`: certified lower-front probability-bound figure.
- `data/r09_initial_failure.log`: initial dtype error, retained for audit.
- All earlier research code/data/figures and solver records preserved. The previous main source and metadata are in `data/r08_*`. No nested older ZIP or duplicate earlier PDF.
- `SHA256SUMS.txt`: internal manifest; outer archive SHA-256 sidecar is provided separately.

## Reproduce
From the extracted root (Python with packages in requirements.txt; TeX Live):

```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python code/r09_verify.py
OPENBLAS_NUM_THREADS=2 python code/r09_transfer_integer.py
python code/r09_decoder_blueprint.py
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

The primary code proposes integer eigenvectors numerically, then verifies them exactly; archived raw vectors can be checked directly. The independent transfer script reconstructs every matrix sign and verifies the exact dyadic enclosure using int64 operations with checked overflow bounds. Numerical outputs (runtime, floating-point diagnostics, plot metadata) may vary. Validate the delivered manifest before rerunning. No new external solver or external-account action is required. Earlier external records are retained for audit, not invoked.
