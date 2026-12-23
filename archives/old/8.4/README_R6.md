# TOPO-QPIC R6 SLIM cumulative package

Integrated English manuscript, source, reproducibility scripts, selected external logs, and historical R1–R5 records. R6 adds a smooth spatial gyromagnetic TM continuum model with certified gap and nonzero Chern invariant modulo three; causal dispersive and infinite-interface construction; finite PEC reference-mode approximation; mixed-fault optimization; and actual corrected Meep verification. Global semiconductor target remains NOT CLOSED.

- Compile: `pdflatex -interaction=nonstopmode -halt-on-error main.tex` (repeat until references stabilize). Main includes R2–R6 sections, all historical results and bibliography. No supplementary manuscript.
- New exact certificate: `OPENBLAS_NUM_THREADS=1 python verify_spatial_R6.py` (NumPy/SciPy; integer verification after trial eigenvectors; about 24 s observed in this session).
- New exact rational verification: `python verify_resources_R6.py`.
- See `spatial_R6.json`, `resources_R6.json`, `SPATIAL_R6.log`, `RESOURCES_R6.log`, `GITHUB_R6.json`, `GITHUB_R6.log`, `STATUS.md`.
- The GitHub workflow is an independently executed public standard benchmark, archived with exact matching Git blob SHA; not a private-device simulation. All R5 failure records are preserved. Deepnote historical record unchanged.
- Verify package: `sha256sum -c SHA256SUMS.txt`.
