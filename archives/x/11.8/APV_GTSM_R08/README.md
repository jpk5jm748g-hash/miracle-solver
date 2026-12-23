# APV–GTSM R08 cumulative authority
13 December 2026 (KST). Han Jae Jun, Chungnam National University.

- `APV_GTSM_R08.pdf` and `.tex`: 49-page English cumulative manuscript, preserving R01–R07 proof content and adding Section 19 (four theorems, three verified finite-matrix response enclosures).
- `verification/github_r08/{large-p2,small-p4}/`: original R07 artifact ZIPs and all extracted members, including successful and failed-run matrices/logs; original SHA-256 and CRC verified. No prior cumulative research ZIP is embedded.
- `code/r08_matrix_certificate.py`: independent exact-dyadic residual and spectral enclosure checks on the archived binary64 projected matrices; NumPy provides numerical candidates, while certificate inequalities use exact integer/fraction arithmetic. Run `OPENBLAS_NUM_THREADS=2 python code/r08_matrix_certificate.py`. Combined `data/r08_matrix_certificate.json` includes exact endpoints and nested ratio. Separate actual run logs are in `verification/`.
- `code/r08_local_bounds.py`: 128 exact scalar finite matching regressions and 81 covariance witnesses. Run `python code/r08_local_bounds.py`.
- `code/cs_dirac_core_parity_ci.py` and `code/workflows/cs-dirac-core-parity-ci.yml`: exact newly submitted public specialist benchmark source; see `verification/GITHUB_R08.md` for the running jobs, original artifacts, hashes, and status.
- Earlier research data, prior proofs, existing device/optical blueprint and solver records retained. Prior README, ledger, build description and manifest preserved under `verification/R07_*`. Superseded R07 cumulative PDF/TeX replaced by R08 cumulative paper (the original R07 input archive remains separate).
- Verify `sha256sum -c SHA256SUMS.txt`. Build twice with `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R08.tex` from the root.

Overall physical research NOT CLOSED. Exact certificates apply only to their stated finite matrices and assumptions, not the exact physical atom or experimental weak charge. No new experimental data. No R08 Deepnote use.
