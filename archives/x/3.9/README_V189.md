# Direct Hamiltonian Thermal Transport — V189 cumulative

Author: Han Jae Jun (Chungnam National University). Date: 2026-11-18 (KST).

## Deliverable

- `DIRECT_HAMILTONIAN_THERMAL_V189_INTEGRATED_20261118.pdf` — the cumulative 531-page A4 portrait English manuscript (all V188 source content retained).
- `DIRECT_HAMILTONIAN_THERMAL_V189_CUMULATIVE_SOURCE.tex` — the complete cumulative English LaTeX manuscript.
- `V189_LAYER_EXPOSURE_UNIQUE_CONTINUATION_ADDITION.tex` — the new, original 2-page appendix and precise local proof of a no-missing-layer conserved-observable theorem.
- `V189_APPENDIX_EXTRACT_20261118.pdf` — the appendix alone.
- `PROOF_AUDIT_V189_KO.md`, `STATUS_V189.csv` — Korean audit / CLOSED ledger.
- `verify_v189.py`, `V189_VERIFICATION.json` — exact symbolic and finite graph checks (no claim of Drude zero or simulation proof).
- `SHA256SUMS.txt` — checksums of the package payload.

## Rebuild

Unzip at the root and run

```sh
pdflatex -interaction=nonstopmode -halt-on-error -jobname=V189_RECOMPILED DIRECT_HAMILTONIAN_THERMAL_V189_CUMULATIVE_SOURCE.tex
```

three times (tables of contents/references may be unsettled during early passes). The third run yields 531 A4 pages. All `figures/*.pdf` inputs are included.

## Mathematical scope

V189 gives a genuine finite-volume, full Gibbs L2 unique-continuation theorem for Hamiltonian invariants that omit a complete longitudinal layer. It also establishes quantitative lower bounds on conditional layer momentum influence of the exact Drude projection and of the original Liouville-filtered current. It does **not** prove `D_g=0`, positive finite DC conductivity or nonlinear Fourier hydrodynamics. No simulated drift, ergodic assumption, noise, thermostat or artificial scattering rate is introduced.
