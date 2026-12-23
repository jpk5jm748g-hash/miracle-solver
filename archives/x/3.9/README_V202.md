# Direct Hamiltonian Thermal Transport — V202

Author: Han Jae Jun, Chungnam National University. Date: 2026-11-30 KST.

This is a cumulative research package, not a claim that the open transport problem is solved. The critical new result proves a volume-independent positive floor for the specific V201 corrector ladder, even with infinitely increasing depth. The finite-volume rank-one repair is explicit via Killing-field Gram equations and a dense symmetric tensor range. Higher Hermite spill remains uncontrolled. The new all-time empirical-energy entropy constraint also bounds singular energy concentration, but is not a proof of the Fourier PDE.

Main PDF: `DIRECT_HAMILTONIAN_THERMAL_V202_INTEGRATED_20261130.pdf` (572 pages, A4 portrait). New appendix: `V202_APPENDIX_EXTRACT_20261130.pdf` (5 pages). Main LaTeX: `DIRECT_HAMILTONIAN_THERMAL_V202_CUMULATIVE_SOURCE.tex`. All required inputs are included. Compile with `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V202_CUMULATIVE_SOURCE.tex` three times. Run `python3 verify_v202.py` for exact rational regression checks. Verify file payloads with `sha256sum -c SHA256SUMS_V202.txt`. Verification script does not compute certified high-order Gibbs integrals, actual infrared coefficients, or a hydrodynamic limit. No external solver was run.

The Korean proof audit and STATUS ledger distinguish new mathematical theorems from unresolved physical endpoints. All three physical endpoints remain NOT CLOSED. The archived V201 body is preserved (except the version cover), not independently re-proved.
