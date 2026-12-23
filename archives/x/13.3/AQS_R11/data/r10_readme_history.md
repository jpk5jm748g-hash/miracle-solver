# AQS R10 — cumulative research package
12 December 2026 KST. One latest English A4 manuscript and LaTeX source. All R1–R8 code/data and previous external execution provenance retained. Read STATUS.md for scope and outstanding obligations.

## New R9 replay (local C++ / Python)
Use Python and NumPy from requirements.txt and a C++17 compiler with OpenMP. Run the manifest check before replay; replay can regenerate outputs.
```
sha256sum -c SHA256SUMS.txt
python code/r9_minimum.py 127
python code/r9_minimum.py 251
python code/r9_stability.py
```
- `data/r9_frame_209.csv`: first 209 rows of the R8 frame, numerators divided by 32750; six entries per site in order r_x,r_y,r_z,q_x,q_y,q_z. The minimum verifier uses the original frame prefix directly.
- `data/r9_minimum_certificate_p127.json`, `data/r9_minimum_certificate_p251.json`: actual modular rank certificates, fingerprints and pivot counts.
- `data/r9_stability_bounds.csv`: verified bounds for the separate 216-row frame, zero-based site indices, -1 for singleton.
- `BLUEPRINT.md`: updated three-mode control/readout and inference design. Not a fabricated device.

## Older replay and compilation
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
pdflatex -interaction=nonstopmode -halt-on-error AQS_R9.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R9.tex
```
Only the latest manuscript is included. R8 status, README and blueprint are preserved in data/. The separate ZIP checksum authenticates the distributed archive; the internal manifest verifies individual files.

## R10 replay (13 December 2026)
```
python code/r10_pure.py
python code/r10_stability.py
pdflatex -interaction=nonstopmode -halt-on-error AQS_R10.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R10.tex
```
The first script checks discrete lower bound, exact integer erasure identities, complete-graph 477-row and four-color 216-row designs. The second uses ordinary local binary64 BLAS and exact rational final norm bounds; needs approximately 3 GB RAM and conventional IEEE arithmetic. It does not use a reduced-precision backend. Prior failed runs are retained as `data/r10_stability_first_attempt.log`, `data/r10_stability_second_attempt.log`; the final `data/r10_stability_run.log` records the completed result. The first attempted code is also retained. Earlier R9 commands in this README refer to historical versions; R10 is the current integrated manuscript. No new raw experimental measurements were acquired. The earlier public raw archives themselves are not in the package; their checksums, derived aggregates and replay routes are retained. Local DNS resolution of Zenodo failed in R10.
