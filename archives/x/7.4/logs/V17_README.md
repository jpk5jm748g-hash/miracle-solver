# STRANGE METAL 4-TOOL V17 SLIM CUMULATIVE

Single English manuscript: Han Jae Jun, Chungnam National University, 3 December 2026 (KST), 89 A4 pages. Preserves V1–V16 mathematical sections; adds Section 27, the V17 proof ledger and regression. The V16 Corbino blueprint is retained. The package contains the latest PDF and TeX, 18 regression scripts and 18 JSON results, STATUS, README and SHA256SUMS. No separate supplement or old PDF/source versions are included.

V17 proves a full Hubbard–Holstein normalized charge–heat window at eta=lambda^a for every 0<a<1, with O(sqrt(lambda)) matrix error at a=1/2 and a positive finite matrix bracket at eta=c lambda. Its weighted local covariance and resonant atomic resolvent estimates use Gaussian folding and the inherited small-hopping cluster and oscillator-moment results. The quadratic localized subfamily has a sharp separation of power paths: positive for a<1, zero for a>1, finite positive bounds at a=1. The exact critical scaling function is undetermined. Physical fixed-hopping dc is zero in that localized subfamily, but the interacting conducting phase is NOT CLOSED.

## Reproduce
Requires Python 3, NumPy, SciPy, SymPy, and pdflatex with standard math, geometry, hyperref and TikZ packages.

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for script in verify*.py; do python "$script" || exit 1; done
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error STRANGE_METAL_4TOOL_RIGOROUS_V17_20261203.tex || exit 1
done
```

The new script uses internal finite-dimensional exact diagonalization, finite oscillator test cutoffs, spectral identities and floating-point quadrature. It is not an independent proof of the analytic estimates or a numerical thermodynamic dc calculation. The manuscript's new proof uses untruncated oscillators. Floating-point JSON and PDF metadata may differ across systems; check hashes before reproduction. No specialized external solver, GitHub Actions, Deepnote, experiment, or independent peer review was used in this revision.
