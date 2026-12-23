# Direct Hamiltonian Thermal V187 — cumulative authority package

Full paper: `DIRECT_HAMILTONIAN_THERMAL_V187_INTEGRATED_20261117.pdf` (527 A4 pages).
Reproducible source: `DIRECT_HAMILTONIAN_THERMAL_V187_CUMULATIVE_SOURCE.tex` plus all V001–V187 module sources and `figures/`.
New proof alone: `V187_APPENDIX_EXTRACT_20261117.pdf` (2 pages).
Current verification ledger: `PROOF_AUDIT_V187_KO.md`, `V187_VERIFICATION.json`, `verify_v187.py`.

## Principal new result
Physical longitudinal reversal symmetry on both T^3 and reflected Möbius graphs separates `j` from `Lb` in all spectral windows. For any fixed θ and all N≥3,

`0 ≤ K_{j+θLb}(r)-K_j(r) ≤ θ² r b_*²`.

The DC equivalence of the endpoint-gauge family is therefore uniform and unconditional, though no DC limit is asserted. The full nonlinear Drude zero, DC conductivity, and diffusive Fourier hydrodynamics remain NOT CLOSED.

## Build
Run `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V187_CUMULATIVE_SOURCE.tex` 3 times in the ZIP root. Figures are bundled; no network access required. All SHA-256 entries are listed in `SHA256_V187.txt`.
