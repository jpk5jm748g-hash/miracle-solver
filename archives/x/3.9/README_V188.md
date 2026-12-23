# Direct Hamiltonian Thermal Transport — V188 cumulative

Author: Han Jae Jun (Chungnam National University)
Date: 2026-11-17 (KST)

## Read first

1. DIRECT_HAMILTONIAN_THERMAL_V188_INTEGRATED_20261117.pdf — cumulative A4 English research paper (529 pages).
2. DIRECT_HAMILTONIAN_THERMAL_V188_CUMULATIVE_SOURCE.tex — authoritative cumulative LaTeX source. Requires associated V*.tex, graphics and pdflatex installed.
3. V188_ORBIT_TAIL_DRUDE_CERTIFICATE_ADDITION.tex — exact new appendix source.
4. V188_APPENDIX_EXTRACT_20261117.pdf — last two pages.
5. PROOF_AUDIT_V188_KO.md — Korean proof audit and exact CLOSED vs NOT CLOSED.
6. verify_v188.py / V188_VERIFICATION.json — finite tests, *not* a numerical proof of zero bulk Drude.
7. SHA256SUMS.txt — checksums for all packaged files other than this manifest.

## Rebuild from this ZIP

Run `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V188_CUMULATIVE_SOURCE.tex` three times in the extracted root directory. The first pass may have a different page count because longtable/cross-reference widths need resolving. The third run yields 529 pages. Compare extracted text pages and review displayed equations.

## Scope

V188 proves the actual nonlinear orbit-average diagonal E|A|²→D_g, a reflection-paired probability-tail criterion and quantitative conditional persistent-current events. It does **not** establish D_g=0, positive finite DC conductivity or nonlinear Fourier hydrodynamics. External independent Gibbs sampling and certified continuous ODE integration are not represented by the unit tests.
