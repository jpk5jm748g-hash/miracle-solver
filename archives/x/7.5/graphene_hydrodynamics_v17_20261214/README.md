# Electron Hydrodynamics and Viscous Transport in Graphene — V17

Date: 2026-12-14 KST. Latest-only cumulative archive. English manuscript `graphene_hydrodynamics.pdf` (81 A4 pages), editable LaTeX master `graphene_hydrodynamics.tex`, V17 proof addition `extension_v17.tex`.

## Contents
- V1–V17 cumulative proof sources, seventeen reproduction scripts and seventeen JSON results, existing vector figures.
- V17 global clean regular collision integrability, consistent Lorentz-marginal and weak-coupling collision-measure convergence, and absorbing kinetic trace variational solution.
- `STATUS_V17.txt`, `VERIFICATION_V17.txt`, `RUN_V17.txt`, `verification_v17/` (raw rerun logs, build/environment records), `SHA256SUMS.txt`.
- V15/V16 historical manifests, status, verification and README retained as provenance; they refer to the then-current source/PDF and are not expected to match the edited V17 versions. No nested older ZIP or obsolete compiled paper is included.

## Reproduction
From a separate extracted copy, use Python 3, NumPy, SciPy, Matplotlib, SymPy, mpmath and TeX Live with latexmk. See `verification_v17/Environment.txt` for executed versions.

```sh
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python reproduce.py
python kinetic_spectral_v2.py
python corbino_magneto_v3.py
python corbino_robin_v4.py
python corbino_tomography_v5.py
python interfaces_v6.py
python continuum_v7.py
for v in 8 9 10 11 12 13 14 15 16 17; do python premeasurement_v${v}.py; done
latexmk -pdf -interaction=nonstopmode -halt-on-error graphene_hydrodynamics.tex
```
The new three lattice histogram calculations are diagnostic, not rigorous continuum integral enclosures; they do not calculate physical SI viscosity. The analytic proof establishes finiteness without reliance on these grids. The complete microscopic premeasurement theory remains NOT CLOSED. No device design, professional external solver, or experimental result in V17.
