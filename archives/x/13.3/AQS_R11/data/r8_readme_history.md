# AQS R8 — cumulative research package
3 December 2026 KST. One latest English A4 manuscript and LaTeX source. R1–R7 code/data and external execution provenance retained. Read STATUS.md for scope and unresolved obligations.

## New R8 replay (local computation)
Install Python dependencies from requirements.txt and provide a C++17 compiler with OpenMP support (tested g++ 14.2.0).
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python code/r8_verify.py
OPENBLAS_NUM_THREADS=1 python code/r8_stable_design.py
```
The first script verifies all exact modular pair and singleton ranks from the stored fixed frame and independently tests exact small-system reconstruction. The second constructs the stable pure Pauli frame and checks exact rational time weights. Replay may regenerate output files; check the distributed manifest before running.

- `data/r8_frame_216.csv`: six numerators (r_x,r_y,r_z,q_x,q_y,q_z) per site, all divided by 32750. The rows describe product density states and binary local POVMs; not the archived physical setting codebook.
- `data/r8_rank_certificate.csv`: zero-based site indices, with -1 denoting a singleton; exact modular rank and pivot-minor product.
- `data/r8_pure_frame_495.csv`: 495 fixed pure Pauli settings; symbols map to the 15 basis rows in `data/r8_pure_basis_15.csv` (axes 1=X, 2=Y, 3=Z).
- `data/r8_rational_time_schedule.csv`: exact rational J*t and weight/J for the normalized time derivative; use exact fractions in the certificate and independently bound clock uncertainty.
- `BLUEPRINT.md`: prospective control, preparation, readout and inference architecture. No fabrication claim.

The archived experiments are from Zenodo DOI 10.5281/zenodo.17750419 (CC BY 4.0, original collectors credited). Derived integer aggregates and previous execution records are retained; no new raw data or physical refit. For older replay instructions see data/r7_readme_history.md, data/r6_readme_history.md, data/r5_readme_history.md.

## Compile
```
pdflatex -interaction=nonstopmode -halt-on-error AQS_R8.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R8.tex
```
Only the latest manuscript is included. The separate ZIP checksum authenticates the distributed archive; the internal manifest verifies individual files.
