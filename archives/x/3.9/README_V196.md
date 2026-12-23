# Direct Hamiltonian Thermal Transport — V196 cumulative edition

**Author:** Han Jae Jun — Chungnam National University  
**Date:** 2026-11-24 (KST)  
**Full paper:** `DIRECT_HAMILTONIAN_THERMAL_V196_INTEGRATED_20261124.pdf` (547 A4 pages)  
**Editable source:** `DIRECT_HAMILTONIAN_THERMAL_V196_CUMULATIVE_SOURCE.tex`  
**New standalone appendix:** `V196_APPENDIX_EXTRACT_20261124.pdf` (3 A4 pages)  
**New self-contained LaTeX module:** `V196_FULL_MOMENTUM_INFRARED_MEMORY_AND_CURRENT_PARITY_ADDITION.tex`

The cumulative source preserves the full prior V195 original Hamiltonian paper, including V191's two-page immutable PDF insertion. The page-1 title/date is updated; original V195 pages 2–544 retain extracted text on 543/543 pages.

## V196 exact result

The entire V-dimensional *linear momentum* Mori block of the **original nonlinear deterministic Hamiltonian** admits an exact **unregularized** Schur complement and an infrared positive memory matrix, uniform in volume/topology:

`(nu^2/(2r)) I <= Sigma(r) <= [nu^2 + 12Omega^2 + 72gT/nu^2]/r I` for `0<r<=nu/sqrt(2)`.

This follows from momentum as an exact Liouville coboundary, Brascamp–Lieb for the true Gibbs potential, and spectral Gram inversion. All momentum modes have quadratic near-zero spectral mass, and the original nonlinear energy current is dynamically orthogonal to their entire sector by simultaneous canonical inversion.

**Scope:** CLOSED for the proved momentum-sector operator theorem. **NOT CLOSED:** global winding-current Drude zero, positive finite DC, and nonlinear Fourier hydrodynamic limit.

## Verification

Run `python verify_v196.py` for physical graph/Hessian and finite-dimensional Mori algebra tests. `PROOF_AUDIT_V196_KO.md` records the mathematical domain and precise non-implications. `V196_VERIFICATION.json` records 12,256 checks. `SHA256SUMS_V196.txt` and `MANIFEST_V196.json` provide per-file integrity checks. `BUILD_NOTES_V196.md` records the independent zip extraction and recompilation check.

All previous mathematical addition modules and figure dependencies are present; the superseded V195 full PDF/source/manifest/checksum are omitted from the current slim package.
