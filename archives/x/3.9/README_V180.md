# Direct Hamiltonian Thermal — V180 final cumulative package

Author: Han Jae Jun, Chungnam National University  
Date: 2026-11-09 (KST)

**Main artifact:** `DIRECT_HAMILTONIAN_THERMAL_V180_INTEGRATED_20261109.pdf` (A4, 510 pages).

**Recompilable main source:** `DIRECT_HAMILTONIAN_THERMAL_V180_CUMULATIVE_SOURCE.tex`, its referenced Vxxx proof files, and original figures.  Run: `latexmk -pdf -interaction=nonstopmode -halt-on-error -jobname=DIRECT_HAMILTONIAN_THERMAL_V180_INTEGRATED_20261109 DIRECT_HAMILTONIAN_THERMAL_V180_CUMULATIVE_SOURCE.tex`.

**V180 additional proof:** `V180_EXPLICIT_HERMITE_CHANNEL_CORRECTORS_ADDITION.tex`; extracted proof PDF 508–510; `PROOF_AUDIT_V180_KO.md`; executable local checker `verify_v180.py` and saved result `V180_VERIFICATION.json`.

**Scope:** Direct original 3D deterministic pinned-quartic Hamiltonian, no thermostat or phenomenological damping. New V180 contributions: exact Liouville-force conditional Hermite 0/2 decomposition, uniform strictly positive second-chaos force variance, uniform first-derivative bound, explicit polynomial rank-0/2 correctors and two-dimensional Gram upper certificate. Previously established configuration Hodge and general spectral variational identities are not claimed as new.

**Physical endpoints:** Bulk fixed-g Drude zero, finite strictly positive DC conductivity and nonlinear N² Fourier law are **NOT CLOSED**.

**Audit:** `STATUS_V180.csv`, `BUILD_NOTES_V180.md`, SHA256 manifest, ZIP CRC verification.
