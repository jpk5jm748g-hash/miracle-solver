# APV–GTSM R06 cumulative authority
12 December 2026 (KST). Han Jae Jun, Chungnam National University.

- `APV_GTSM_R06.pdf` / `.tex`: English cumulative article, A4, 41 pages, retains R01–R05 and adds R06 proofs and evidence. Extract the entire archive before building.
- `code/r06_ring_certificate.py`, `data/r06_ring_certificate.json`: exact rational global ring optimum certificates. Verify all 1,886 leaves and six lower/upper brackets with `python code/r06_ring_certificate.py --verify`. The float search is not required to verify; run without `--verify` to regenerate.
- `code/r06_local.py`: synthetic response, inertia, dispersion, nuclear-radius and calibration checks; `data/r06_local.json` and logs contain outputs. `code/r06_blueprint.py` produces the vector functional blueprint `data/r06_blueprint.pdf`.
- `code/cs_dirac_active_ci.py` and matching workflow: exact source submitted to public GitHub standard runners; source blobs verified, results not available when archived. Do not mistake submission for a completed run. See `verification/GITHUB_R06.md` for status and identifiers. Historical R05 original downloaded artifact ZIPs are retained separately for audit.
- `verification/STATUS.md`, `verification/R06_INPUT_CHECK.md`, `verification/BUILD.md`: evidence and reproducibility. No Deepnote used in this revision; older logs are provenance only. No private research manuscript or proof uploaded to public repository.
- Verify `sha256sum -c SHA256SUMS.txt`. Build twice from root: `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R06.tex`.
- Overall physical target NOT CLOSED: complete four-component neutral-Cs correlated weak response and truncation bounds, finite electroweak matching, actual nuclear covariance and apparatus calibration remain open. Exact global ring brackets are model-specific, not global research completion or physical efficiency percentages.
