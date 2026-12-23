# NMQ R05 — Slim cumulative authority package

**30 November 2026 KST**. R01–R05 single integrated English A4 manuscript. `manuscript.pdf` is the authority; `manuscript.tex` and `figures/` are the source. Historic data and certificates are preserved. No previous PDFs or nested ZIPs are included.

## Reproduce R05
Run from the package directory:

```sh
python code/r05_certificate.py
python code/r05_symbolic.py
python code/r05_tomography.py
python code/r05_energy.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

Executed versions: Python 3.13.5, NumPy 2.3.5, SymPy 1.14.0. The recovery and energy scripts require only Python standard library. The tomography script generates aggregate simulated binomial counts with a fixed NumPy PCG64 seed; exact Choi positivity is verified by SymPy. `r05_symbolic.py` proves dual slack positivity continuously via exact polynomial transformations and Bernstein coefficients. Prior QuTiP reproduction requirements and instructions remain in `requirements.txt`, `data/r04_historical_readme.md`, and other historical records. R04 external runs are in `data/r04_deepnote_runs.json`.

### R05 data
- `data/r05_recovery_certificate.json`: exact rational lower/upper objectives, decoder parameter, dual matrices and all principal minors for 102 access probabilities.
- `data/r05_symbolic_certificate.json`: exact symbolic determinants and Bernstein coefficients covering the full nontrivial recovery interval.
- `data/r05_tomography_certificate.json`: exact estimated Choi numerators, 16 leading principal minors, causal checks and error bounds; counts and 256 product prediction CSVs.
- `data/r05_energy_certificate.json`: exact SI load energies for 64 Fourier budgets.
- `STATUS.md`: mathematical closure domains, blockers, provenance, and residual obligations. Synthetic draws are not experiments; historic external checks are not new GitHub runs.

Verify original packaged files before regeneration: `sha256sum -c SHA256SUMS.txt`. The separate archive SHA-256 file verifies the ZIP bytes. Regeneration can change environment metadata and build timestamps, so the package hash is not a hash of a regenerated PDF.
