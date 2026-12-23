# QTUR R06 — SLIM CUMULATIVE research package
Date: 12 December 2026 (KST). Author: Han Jae Jun, Chungnam National University.

**Authority:** `main.pdf` (58 A4 pages), built from `main.tex` + `r06_extension.tex` and the included figures. All earlier analytic material and results are retained, with R05's closure ledger explicitly historical. No earlier ZIP or redundant prior authority PDF is nested. The canonical input was the verified R05 ZIP, not the incomplete separately mounted directory.

R06: finite-speed mixed-qutrit current register; exact energy and time ledger for thermal SWAP reset; sharp net-output threshold; exact joint finite-block readout/net-work statistics; sufficient full-path compression and residual entropy; certified maximum net power and precision-constrained power; updated logical circuit blueprint.

- `blueprint_r06.pdf`, `power_r06.pdf`: circuit and normalized design plot.
- `verify_r06.py`, `verify_records_r06.py`: finite-state and explicit quantum-circuit checks, and complete path/HMM enumeration.
- `certify_r06.py`, `certify_precision_r06.py`: outward-rounded interval certificates; the exact decimal inputs and rational subdivision algorithm are inside the scripts.
- `results_r06.json`, `results_records_r06.json`, `certificate_r06.json`, `certificate_precision_r06.json`: actual outputs.
- `STATUS.md`: current verification and remaining obligations. Historical manifests are not current manifests.
- `SHA256SUMS.txt`: current package integrity; `sha256sum -c SHA256SUMS.txt` from extracted root.

Run with Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and Matplotlib. See BUILD.txt. The R01 Deepnote execution is historical. No new external solver, fabrication, measurement, or independent laboratory replication was performed. The normalized resources are design inputs and not measured SI specifications.
