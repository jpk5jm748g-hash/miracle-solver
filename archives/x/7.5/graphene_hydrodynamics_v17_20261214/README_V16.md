# Electron Hydrodynamics and Viscous Transport in Graphene — V16

Date: 2026-12-12 KST. Latest-only cumulative research archive. English manuscript: `graphene_hydrodynamics.pdf` (76 A4 pages). LaTeX master: `graphene_hydrodynamics.tex`; V16 addition: `extension_v16.tex`.

## Contents
- Cumulative V1–V16 manuscript and prior proof sources, sixteen Python programs and sixteen JSON outputs, existing vector figures.
- V16 regular zero-transfer theorem and explicit screening box, global energy-mode collision-form theorem, finite-rank dressed Abel stability, contact-defect certificate.
- `STATUS_V16.txt`, `VERIFICATION_V16.txt`, `RUN_V16.txt`, `SHA256SUMS.txt`.
- V15 status, verification, README and historical SHA-256 manifest retained as provenance. The historical manifest refers to V15 and is not expected to match the modified V16 master/PDF. No nested old ZIP or obsolete compiled paper is included.

## Reproduction
Run from a separate extracted copy. Dependencies: Python 3, NumPy, SciPy, Matplotlib, SymPy, mpmath, TeX Live with latexmk.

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
for v in 8 9 10 11 12 13 14 15 16; do python premeasurement_v${v}.py; done
latexmk -pdf -interaction=nonstopmode -halt-on-error graphene_hydrodynamics.tex
```

V16 arithmetic certificates are exact where identified as rational. Floating-point geometry and finite-matrix diagnostics do not certify a physical continuum viscosity. The complete physical microscopic-to-device theory remains NOT CLOSED. Device design deferred by request. No specialist solver used, no GitHub Actions, no experimental data. See STATUS_V16 for remaining obligations.
