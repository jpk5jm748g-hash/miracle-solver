# Direct Hamiltonian Thermal — V181 slim cumulative

- Author: Han Jae Jun (Chungnam National University)
- Date: 2026-11-10 KST
- System: unchanged pinned quartic 3D Hamiltonian, original T³ and reflected successor geometries.
- Latest cumulative PDF: `DIRECT_HAMILTONIAN_THERMAL_V181_INTEGRATED_20261110.pdf` (513 A4 pages).
- Full LaTeX: `DIRECT_HAMILTONIAN_THERMAL_V181_CUMULATIVE_SOURCE.tex` plus all included `.tex` source modules and `figures/`.
- New theorem source: `V181_FOURTH_HERMITE_FORCE_CORRECTOR_ADDITION.tex`.
- New proof-only PDF: `V181_APPENDIX_EXTRACT_20261110.pdf` (3 pages).
- Reproducible checks: `verify_v181.py`, `V181_VERIFICATION.json`.
- Proof audit: `PROOF_AUDIT_V181_KO.md`.
- Status: rank-four norm/cross/Gram strict gain CLOSED; bulk Drude-zero, positive finite DC, nonlinear Fourier hydrodynamics NOT CLOSED.

Reproduction: `python verify_v181.py`; then run `pdflatex` four times from a fresh directory for stable table-of-contents page references on the cumulative LaTeX inside the extracted ZIP directory (see `BUILD_NOTES_V181.md`). ZIP intentionally excludes old integrated PDFs, ZIP archives, and rendered preview PNG files. Earlier theorem source and verifier scripts are retained.
