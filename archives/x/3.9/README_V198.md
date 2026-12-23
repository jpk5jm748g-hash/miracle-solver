# Direct Hamiltonian Thermal Transport V198

Current integrated authority: `DIRECT_HAMILTONIAN_THERMAL_V198_INTEGRATED_20261125.pdf` (553 A4 portrait pages). The cumulative source and all needed proof modules and figures are included. New material: V198.1–V198.3 on pages 551–553. The previous V197 body is retained (pages 2–550; cover/version changed).

Build in the extracted directory with three passes:

    pdflatex -interaction=nonstopmode -halt-on-error -file-line-error DIRECT_HAMILTONIAN_THERMAL_V198_CUMULATIVE_SOURCE.tex

Run `python verify_v198.py` for deterministic exact-rational algebra and graph-structure checks (Python standard library only). The check does not compute the true cutoff Gibbs moments or verify long-time thermal decay. The new theorem provides a complete energy-localized hierarchy, not a solution of the original bulk Drude, DC, or Fourier problem. See `PROOF_AUDIT_V198_KO.md`, `STATUS_V198.csv` and `BUILD_NOTES_V198.md`.
