# Quantum Near-Field Thermal Radiation — NFTR V9 cumulative archive
12 December 2026 KST. Cumulative English theoretical manuscript, model-level drawings, reproducible calculations and external solver evidence. Not an experimental or fabrication release.

- `manuscript.pdf` / `manuscript.tex`: V1--V9; every earlier extension retained. `v9_extension.tex`: new mathematical proofs, harmonic/frozen-mode/assembly evidence and direct global efficiency certification.
- `blueprint_v9.pdf` / `.tex`: separate TPV efficiency witness and explicit additional-loss budget. V7/V8 blueprints retained.
- `certify_efficiency_v9.py`, `efficiency_v9.json`, `efficiency_v9_run.log`: refined outward numerical enclosure (same arithmetic assumptions as V8). `efficiency_v9_coarse.*`: initial lower-resolution diagnostic, superseded by fine result. 
- `advance_v9.py`, `v9_results.json`, `v9_run.log`: raw artifact checks and extraction, finite-difference and loss-budget results.
- `github_solver/`: all new original GitHub artifact ZIPs including failed MPI run, precise workflows, commit/run/artifact metadata and blob checks. No proprietary geometry sent to public repo.
- `STATUS.md`: exact scope and remaining obligations. V8 status and integrity manifest retained.

Reproduce from extracted folder: `sha256sum -c SHA256SUMS.txt`; `python advance_v9.py`; `OPENBLAS_NUM_THREADS=1 python certify_efficiency_v9.py 4096 4096 698 3000` (numerically intensive); `pdflatex manuscript.tex` twice; `pdflatex blueprint_v9.tex`. Earlier reproduction scripts and evidence are retained. Python requires NumPy, SciPy and mpmath. Run scripts after verifying archive because they overwrite their generated outputs. Overall research: NOT CLOSED.
