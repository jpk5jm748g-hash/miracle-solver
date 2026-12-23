# STRANGE METAL 4-TOOL V18 — cumulative research package

Han Jae Jun, Chungnam National University. 12 December 2026 (KST). Latest single English manuscript: 96 A4 pages. This package preserves the V1–V17 mathematical sections and all 18 legacy scripts and JSON records, adds the V18 critical-scale quadratic theorem, measurement design, verification code/results, and logs. It contains no nested historical ZIP or duplicate old PDF/source. See STATUS.md for scope and limitations.

Main new theorem: the normalized quadratic charge–heat Kubo matrix on eta=c lambda converges to the atomic zero-frequency matrix times pi*c/sqrt(c^2+4t_1^2). This resolves the V17 quadratic critical bracket with a volume-independent remainder O(lambda^(1/8)); it does not solve interacting conducting dc. The Corbino fixture uses reference dimensions and illustrative material values only.

## Reproduce
Requires Python 3, NumPy, SciPy, SymPy, and pdflatex with standard math, geometry, hyperref and TikZ packages. Verify the archive before rerunning (scripts overwrite local JSON and LaTeX may change PDF metadata).

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in verify*.py; do python "$script" || exit 1; done
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error STRANGE_METAL_4TOOL_RIGOROUS_V18_20261212.tex || exit 1
done
```

19 Python scripts and 19 result JSON files are included, with executed stdout and compile logs under logs. The V17 README, status and hashes there are historical records (their old PDF and TeX names are intentionally superseded). No specialist external solver or external data upload was necessary. Numerical tests are finite and floating point. See verified_v18_results.json for software versions, full pair quadratures, finite-cube ensemble values, unitary tests and reference fixture sizing.
