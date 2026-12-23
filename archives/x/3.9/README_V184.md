# V184 — Direct Hamiltonian Thermal, slim cumulative deliverables

- Author: Han Jae Jun, Chungnam National University
- Date: 2026-11-12 KST
- Original model: deterministic, pinned nearest-neighbour quartic 3D Hamiltonian, T^3 periodic and reflected Mobius graph.
- New local proofs: exact forward/backward time-domain optimizer, Pythagorean squared graph loss, midpoint and all-fixed-order positive Gauss quadrature, finite-clock true Drude diagonal.
- Model status: D_g=0 NOT CLOSED; positive finite DC NOT CLOSED; nonlinear N^2 Fourier hydrodynamics NOT CLOSED.

## Main files

- `DIRECT_HAMILTONIAN_THERMAL_V184_CUMULATIVE_SOURCE.tex`: full cumulative LaTeX source.
- `DIRECT_HAMILTONIAN_THERMAL_V184_INTEGRATED_20261112.pdf`: full A4, 521 pages.
- `V184_DIRECT_TIME_OPTIMAL_CORRECTOR_ADDITION.tex`: new two-page proof module.
- `V184_APPENDIX_EXTRACT_20261112.pdf`: new proof only.
- `verify_v184.py`, `V184_VERIFICATION.json`: executable local checks and summary.
- `PROOF_AUDIT_V184_KO.md`, `STATUS_V184.csv`, `BUILD_NOTES_V184.md`: status and audit trail.
- `SHA256SUMS_V184.txt`: hashes of all included files except itself and final zip.

## Recompile

`pdflatex -interaction=nonstopmode -halt-on-error -jobname=DIRECT_HAMILTONIAN_THERMAL_V184_INTEGRATED_20261112 DIRECT_HAMILTONIAN_THERMAL_V184_CUMULATIVE_SOURCE.tex`

Run this **three times** from the ZIP extraction root. Keep the `figures/` directory in place. The previous 519-page document content is maintained; only the cover/version changes and two final pages are appended.
