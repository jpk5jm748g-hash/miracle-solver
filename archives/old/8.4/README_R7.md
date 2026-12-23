# TOPO-QPIC R7 SLIM cumulative research package

English integrated manuscript (A4, 62 pages), complete R1–R7 source, reference blueprint, exact arithmetic code, archived integer trial vectors, verification records and prior external solver evidence. Global target: NOT CLOSED.

- PDF: `main.pdf`; compile `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice. All R2–R7 sections are integrated, not separate supplements.
- R7 exact Chern certificate: `OPENBLAS_NUM_THREADS=1 python verify_chern_R7.py 64 --read`. This uses the archived integer vectors and the R6 continuum gap. To regenerate trial vectors: omit `--read`. Recheck R6 gap separately using `OPENBLAS_NUM_THREADS=1 python verify_spatial_R6.py` (prior R6 execution retained). The continuum Chern proof is not a sampled Berry-flux claim.
- R7 exact system check: `python verify_system_R7.py`. Regenerate the vector reference-device schematic using `python blueprint_R7.py`.
- Results: `chern_R7.json`, `system_R7.json`, `CHERN_R7.log`, `CHERN_R7_replay.log`, `SYSTEM_R7.log`; `STATUS.md` gives precise scope. Prior GitHub Meep/Arb/MPB results and failures remain archived. R7 used no new specialized external solver.
- Required Python environment: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 for the executed checks (historical requirements are retained separately). Matplotlib for diagrams. Exact replay does not call the eigensolver.
- Check current package: `sha256sum -c SHA256SUMS.txt`. `SHA256SUMS_R6.txt` preserves the old manifest with the old paths for provenance, not a second current-version manifest.

This is an analytical reference device and mathematical certificate, not a fabricated semiconductor chip, calibrated actual-material FDTD simulation, or measured efficiency claim.
