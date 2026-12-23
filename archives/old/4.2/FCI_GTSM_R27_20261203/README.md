# R27 — Charged rare-island spectra and exact Hall constraints
Han Jae Jun · Chungnam National University · 3 December 2026 (KST)

Cumulative R01–R27 archive. The original full canonical CAR Hamiltonian is unchanged (m=-1, U=2, V=1, N=M/3). The grand-canonical charged probe explicitly fixes a chemical potential and does not assume that the ground charge equals M/3. The new results refute a positive uniform canonical charge gap at fixed Gaussian variance, give charged local spectral tails including physical boundaries, constrain possible clean rank-three sectors and Chern gaps, and prove a finite local-field splitting. They do not establish the eventual clean fractional topological phase or a mobility gap.

## Files and reproduction
- `FCI_AUTHORITY_R27_20261203.pdf`: continuous A4 Main (80 pages) + Supplement (75 pages), 155 pages total.
- `Main.tex`, `Supplement.tex`, `R27_main.tex`, `R27_supp.tex`: complete English sources and new proofs.
- `src/check_R27.py`, `results/R27_exact.json`: exact arithmetic and covariance tests. The general results are analytic; auxiliary reservoir tests do not simulate the original microscopic model.
- `results/R27_R26_input_hashcheck.txt`, `results/R27_R25_aggregation.log`, `results/R27_legacy_tests.log`: current verification records.
- `STATUS.txt`: controlling R27 T1–T9 ledger, with prior ledgers retained. `SHA256SUMS.txt`: exact content manifest.

```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python src/check_R25.py
OPENBLAS_NUM_THREADS=1 python src/test_all.py
python src/check_R27.py
make pdf
```

New checks use standard-library Python; the legacy tests use NumPy/SciPy. PDF compilation uses pdflatex/latexmk and PyMuPDF for merging/preflight. The historical large matrix certificates have been preserved rather than rerun. The public and private repositories were not modified; no external professional solver was required and no Deepnote execution was performed. No independent peer review or experiment is claimed.
