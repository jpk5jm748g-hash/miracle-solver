# QTUR R07 — SLIM CUMULATIVE

Main deliverable: `main.pdf` (68 A4 pages) and `main.tex`, including `r06_extension.tex` and `r07_extension.tex`. All R01–R06 evidence remains cumulative; old version metadata is historical, not current manifest. `blueprint_r07.pdf` is a vector logical circuit, not a fabrication mask.

R07 new files:
- `verify_r07.py`, `results_r07.json`: 12-state population/reward kernel, geometric heat formula, normalized optimization, 200 probability and 40 matrix tests.
- `audit_finite_bank_r07.py`, `results_finite_bank_r07.json`: full 432-state dilation, heat/entropy ledger, 80 replacement and 80 speed tests.
- `calibrated_r07.py`, `results_calibrated_r07.json`: exact conditional-channel calibration, numerical examples.
- `certify_r07.py`, `certificate_r07.json`: global mean-power interval certificate.
- `certify_precision_witness_r07.py`, `certificate_precision_witness_r07.json`: raw-trit feasible witness, not calibrated optimum.
- `certify_calibrated_r07.py`, `certificate_calibrated_r07.json`: calibrated unbiased-current feasible witness.
- `tighten_precision_r06_r07.py`: incomplete attempted tightening of earlier constrained upper; timeout recorded in `STATUS.md` and execution log.
- `plot_r07_blueprint.py`: source for circuit blueprint.

See `STATUS.md` for exact domain and remaining obligations. Run `sha256sum -c SHA256SUMS.txt` before reproduction. Use `replay_r07.sh` in a working copy, because verification scripts regenerate output files. Read the manuscript and `BUILD.txt` for assumptions. No external solver or hardware test occurred in R07; historical R01 Deepnote evidence is retained only for provenance.
