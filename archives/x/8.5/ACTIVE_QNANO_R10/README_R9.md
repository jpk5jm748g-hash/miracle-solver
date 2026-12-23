# ACTIVE QNANO R9 — cumulative research package

13 December 2026 KST. English cumulative 77-page manuscript; latest two-page engineering blueprint; all earlier source, numerical records and diagrams preserved from R8, with earlier ledgers retained. R9 adds exact erasure-channel and robust finite-pulse results and a Maxwell residual bridge. Scope, assumptions and unresolved hardware obligations: STATUS.md.

## Reproduction

- `python verify_r9.py > replay.json && cmp replay.json verification_r9.json` (standard library, exact fractions).
- `python draw_architecture_r9.py` (ReportLab; blueprint regeneration).
- `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice (English cumulative manuscript; standard LaTeX packages).
- `sha256sum -c SHA256SUMS` (package integrity).
- `meep_hybrid_test.py` is an unexecuted private exploratory diagnostic, not a verified chip model. Intended PyMeep 1.36.0. Do not interpret half-plane flux as calibrated port power. Use the private research environment only for unpublished design inputs.
- `github_meep/`: public generic benchmark workflow versions, standalone script, run IDs/commits and selected failed-log excerpt. The first install failed; the retry was queued at the last verification. No successful solver result or raw artifact included. See RUNS.json.

No actual chip, measured control efficiency, or material-independent 100% energy/fidelity claim. Keep the cumulative package private; only the generic public benchmark was committed externally.
