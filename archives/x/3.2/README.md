# QTUR R08 SLIM CUMULATIVE
13 December 2026 KST. Integrated English paper (76 A4 pages), LaTeX sources, vector normalized circuit blueprint, historical R01–R07 evidence and new R08 proof/certificates.

- `main.pdf`, `main.tex`, `r08_extension.tex`: current manuscript and added proofs.
- `certify_dual_r08.cpp`, `certificate_dual_r08.json`, `certificate_full_reset_r08.json`: exhaustive constrained dual bounds.
- `certify_witness_r08.py`, `certificate_witness_r08.json`: 45-digit feasible original-device witness.
- `verify_recorder_r08.py`, `certify_recorder_r08.py`, `certificate_recorder_r08.json`: finite thermal recorder, shared-label covariance and energy ledger.
- `audit_dual_r08.py`, `audit_point_envelope_r08.py`, `audit_recorder_bound_r08.py`: independent audits.
- `blueprint_r08.pdf`, `plot_r08_blueprint.py`: circuit-level design; not a fabrication drawing.
- `logs_r08/`: actual execution logs including interrupted tighter target. `STATUS.md` gives precise claim domains. `SHA256SUMS.txt` verifies all archive files except itself.

Run `bash replay_r08.sh` in a copy of the archive directory (it regenerates output certificates). The compilation uses ordinary IEEE binary64 with contraction and fast-math disabled; no commercial solver or external compute. `pdflatex` three passes builds the manuscript. Historical files preserved; no nested ZIP.
