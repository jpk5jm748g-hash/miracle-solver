# QCHAOS R08 — SLIM CUMULATIVE (13 December 2026 KST)

**Rigorous Quantum Chaos, Information Scrambling and Universal Operator Growth**

English cumulative paper, 79 A4 pages. R08 adds exact refined three-dimensional front certificates, fixed-integer-time local Floquet spectral transfer, a finite-range interacting frozen-control localization and local recovery theorem, and physical MSS edge and direct-sum obstruction bounds. The general deterministic quantum chaos problem remains open. Read STATUS.md for the precise scope.

## Files and reproducibility
- `main.pdf`, `main.tex`, `r02.tex`–`r08.tex`: cumulative manuscript and source.
- `code/r08_verify.py`: exact arithmetic and separate floating-point checks.
- `data/r08_results.json`, `data/r08_raw.npz`, `data/r08_local_run.log`: full new certificates, input/output arrays and runtime evidence.
- `figures/r08_speed.pdf`, `figures/r08_fragment.pdf`: new figures.
- `figures/r06_ring_blueprint.pdf`, `code/r06_ring_blueprint.py`: original six-qubit logical ring design, preserved.
- `data/r07_*` and all earlier research files: original results and prior audit records. Historical external solver files are retained for audit only, not rerun.
- `SHA256SUMS.txt`: current manifest. The separate ZIP digest is supplied alongside the archive.

From the extracted root, using local standard Python and installed NumPy, SciPy, matplotlib, threadpoolctl:

```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r08_verify.py
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

The verifier regenerates R08 data and figures (runtime/platform metadata and PDF metadata can differ; verify the delivered manifest before rerunning). Exact rational/integers are independent of floating-point precision; numerical residuals are not interval proofs. Rebuild uses all preserved source inputs. Older reproduction instructions are preserved in `data/r07_readme.md` and historical README snapshots. No external specialized solver or new external account action is required for R08.
