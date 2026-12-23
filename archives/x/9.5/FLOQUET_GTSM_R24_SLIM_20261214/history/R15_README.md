# FLOQUET GTSM R15 — cumulative research article

Single English A4 portrait manuscript (`main.tex`, `main.pdf`, 99 pages), R1–R15. The new R15 section proves a volume-independent infinite-temperature Davies gap and explicit finite-temperature comparison, maps the crossed cycle to an open four-dimensional-site chain for an attributed all-temperature engineered Gibbs sampler theorem, proves an exact noncommuting noise floor, and derives a noncommuting spectral resolvent with controlled spatial/temporal cutoffs. Its scope ledger distinguishes false universal assertions, unresolved original-bath questions, and missing hardware data.

## Reproduction
Install `requirements.txt` in a Python environment. From the extracted archive root:
```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r15.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r13.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r14.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
Check archive contents before reproducing: `sha256sum -c SHA256SUMS.txt`. Reproduction may modify result files; compare numerical quantities within numerical tolerances, not exact file hashes afterward. See `STATUS.txt` and `audit_logs/` for the current-session checks, and earlier statuses in `history/`. Prior R1–R12 scripts/results are inherited and hash-checked; their previous execution logs are retained, not presented as new runs. R13–R15 rechecks were run in this session. Numerical checks are floating-point cross-checks only; the analytic arguments are in the paper.

## Scope
The all-temperature uniform-gap alternative uses the particular CKG sampler from Bergamaschi–Chen (arXiv:2510.08533v2), not the original positive-temperature secular Davies bath. Its bound is attributed, not an independent proof or numerical calibration. R15's reset-noise example disproves frequency-only suppression of arbitrary fixed Markov noise. No measurements, arbitrary-bath line shape, or 100% apparatus efficiency are asserted. The explicit remaining claims are in STATUS and the final proof ledger.
