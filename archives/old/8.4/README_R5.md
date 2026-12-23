# TOPO-QPIC R5 (cumulative SLIM)
Single integrated English LaTeX manuscript and PDF with R1–R5 proofs; source and reproducibility code, not experimental validation. Read STATUS.md for scope.

- Compile: `pdflatex main.tex` (repeat until cross-references stabilize).
- Local R5: `python verify_R5.py` (Python 3.13.5, NumPy 2.3.5, SciPy); `python plot_R5.py` (Matplotlib). Fraction calculations are exact; transfer diagnostics are floating-point. `verification_R5.json` includes all feasible layout intervals and exact winning bandwidth endpoints.
- External R5: `arb_gyro_R5.py` requires `python-flint==0.8.0` (192-bit); original GitHub workflow `github_arb_R5.yml`. `github_meep_R5_attempt*.yml` records failed runs, not validated simulations. `GITHUB_R5.json` and `.log` give IDs, exact code provenance and selected actual output lines.
- Earlier `README_R*.md`, `STATUS_R*.md` and solver files are retained for historical traceability. A historical blocked Deepnote run is not a success.
- Verify: `sha256sum -c SHA256SUMS.txt`.
No unpublished research was written to the public solver repository. The integrated manuscript is not a certification of actual fabricated semiconductor hardware.
