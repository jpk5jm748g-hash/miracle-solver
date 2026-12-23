# Direct Hamiltonian Thermal Transport V200

Author: Han Jae Jun, Chungnam National University. 2026-11-27 (KST).

The new four-page module is `V200_QUARTIC_INVARIANTS_AND_INITIAL_THERMODYNAMICS_ADDITION.tex`; its appendix PDF is extracted from the cumulative paper. The authoritative cumulative English source and PDF preserve the original V199 body. This release excludes fourth-degree momentum-odd polynomial invariants, derives a finite-volume tail requirement for actual current resolvents, and identifies the initial macroscopic energy for bounded-amplitude compatible nonuniform Gibbs states. All three global transport endpoints remain open within this work.

Rebuild from the extracted ZIP root using `pdflatex -interaction=nonstopmode -halt-on-error -file-line-error DIRECT_HAMILTONIAN_THERMAL_V200_CUMULATIVE_SOURCE.tex` three times. Run `python verify_v200.py` for the exact structural checks and `sha256sum -c SHA256SUMS_V200.txt` for file integrity. Python verification tests algebra and finite lattice structures, not actual high-order Gibbs integrals or limiting dynamics. See `PROOF_AUDIT_V200_KO.md` and `STATUS_V200.csv` for the proof boundary.
