# Electron Hydrodynamics and Viscous Transport in Graphene — V15

Date: 2026-12-03 KST. Latest-only cumulative research archive. English manuscript: `graphene_hydrodynamics.pdf` (72 A4 pages). LaTeX master: `graphene_hydrodynamics.tex`; V15 addition: `extension_v15.tex`.

## Contents
- Cumulative V1–V15 paper and LaTeX source, with prior proof sections retained.
- Fifteen Python reproduction programs and their JSON output records.
- Existing vector figures, V15 status, reproduction log, SHA-256 manifest.
- New V15 results: global lattice collision-shell construction, static/fixed-width collision forms, free four-leg Born spectral limit, passive-terminal residual certificate.

## Reproduction
Use Python 3 with NumPy, SciPy, Matplotlib, SymPy, and mpmath; TeX Live with latexmk for the PDF. Run the following in the extracted directory, preferably in a separate copy so the original file hashes remain unchanged:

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
for v in 8 9 10 11 12 13 14 15; do python premeasurement_v${v}.py; done
latexmk -pdf -interaction=nonstopmode -halt-on-error graphene_hydrodynamics.tex
```

V15 imports a published preprint's fixed-lattice dispersive estimate (arXiv:2503.08996) and proves the global collision-shell consequences analytically. The numerical FFT shell table is a finite-grid diagnostic, not a rigorous viscosity enclosure. The terminal residual inequality was checked with exact rational arithmetic on a specified two-stream slab. See `STATUS_V15.txt` for unresolved physical obligations and scope. Overall microscopic-to-device theory remains NOT CLOSED; device design deferred by user request. No professional external solver or experimental data used.
