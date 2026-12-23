# STRANGE METAL 4-TOOL V19 — cumulative research package

Han Jae Jun, Chungnam National University. 14 December 2026 (KST). Latest English manuscript: 101 A4 pages. V1–V18 mathematical sections and the complete original source/data/log records are preserved, with V19 added as Section 29. Previous PDF/TeX are superseded, not nested as historical ZIPs. The existing dimensioned Corbino fixture is retained.

V19 proves: (1) all-temperature optical kinetic weight via local unitary Gibbs perturbation; (2) joint temperature-window constraint for linear resistivity and operational Planckian scaling, and infrared depletion/negative-correlation necessity; (3) noncommuting matrix memory reciprocity with infrared exponents p and 2-p; (4) all-temperature optical total-mass uniqueness at pressure differentiability points and local probe derivative intervals; (5) explicit error propagation from a projected memory residual to a longitudinal diffusive-scale response. These results do not solve interacting conducting dc or a microscopic Planckian lifetime. See STATUS.md for exact scope.

## Reproduce
Requires Python 3, NumPy, SciPy, SymPy, and pdflatex with standard math, geometry, hyperref and TikZ packages. Verify the archive before rerunning (scripts overwrite local JSON and LaTeX may change PDF metadata).

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in verify*.py; do python "$script" || exit 1; done
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error STRANGE_METAL_4TOOL_RIGOROUS_V19_20261214.tex || exit 1
done
```

20 scripts and 20 result JSON files, original logs, new regression stdout and comparison records, latest compile log, status, and SHA-256 manifest. The old manifests under logs are historical records (old PDF/TeX names intentionally superseded). All 19 old JSON records reproduced byte-for-byte on replay. No specialist external solver was used or needed for these finite calculations. No external data upload or fabrication. No claim that finite calculations certify the unresolved thermodynamic dc.
