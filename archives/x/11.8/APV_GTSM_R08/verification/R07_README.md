# APV–GTSM R07 cumulative authority
12 December 2026 (KST). Han Jae Jun, Chungnam National University.

- `APV_GTSM_R07.pdf` and `.tex`: English cumulative A4 article (46 pages). Preserves R01–R06 research and adds R07 results and five proofs. Replaces the superseded cumulative PDF/TeX rather than nesting older paper ZIPs.
- `verification/github_r07/r06-recovered/`: both original GitHub artifact ZIPs, solver stdout and JSON. SHA-256 matches the original artifact records. The large basis is a cancelled partial DHF result; the small basis is completed finite active CI.
- `code/r07_local.py`, `data/r07_local.json`, `verification/r07_local.log`: reproducible audit and exact rational mathematical regressions. Run `python code/r07_local.py` from the archive root. No external specialist solver is run by this script.
- `code/cs_dirac_active_ci_expanded.py`, `code/workflows/cs-dirac-active-ci-expanded.yml`: byte-verified public benchmark source and workflow for the new run; see `verification/GITHUB_R07.md`. The new run was still in progress at packaging, not counted as a result.
- `code/r06_ring_certificate.py --verify`: recheck the previous exact global optical coupling certificates. Prior raw data, logs, code and vector device blueprint retained.
- `verification/STATUS.md`, `verification/BUILD.md`, `verification/R06_INPUT_CHECK_R07.md`: evidence boundary and build. No Deepnote used in R07; older records are provenance only. No private manuscript or proofs uploaded to the public repository.
- Verify `sha256sum -c SHA256SUMS.txt`. Build twice with `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R07.tex` from the archive root.

Overall physical target NOT CLOSED. A complete all-electron four-component weak response and truncation certificate, finite matched corrections, physical nuclear covariance and real apparatus calibration remain open.
