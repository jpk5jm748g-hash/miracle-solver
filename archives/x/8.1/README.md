# QPIC R11 cumulative research package
2026-12-14 KST. English cumulative manuscript and reproducibility materials, with R10 data retained. Overall physical program NOT CLOSED. Refer to STATUS.md for exact scope and unresolved obligations.

- manuscript.pdf / manuscript.tex: integrated English paper; included section files and figures.
- verify_r11.py: local arithmetic and finite-dimensional matrix diagnostics; requires numpy and scipy. Run `OPENBLAS_NUM_THREADS=1 python verify_r11.py` in the package root. Floating-point diagnostics are not interval proofs. All mathematical proofs appear in the manuscript.
- blueprint_r11.pdf / .png / .py: conceptual finite-device and readout design; not a foundry mask.
- r11_local_checks.json, r11_verification_stdout.log, r11_qutip_crosscheck.json: local outputs.
- github_raw_r11: recovered R10 spin-0 outputs, new Meep and QuTiP solver inputs/output/install logs, exact workflow source and provenance. No unpublished design was uploaded to public repository. Do not treat generic reference outputs as material-specific performance.
- github_evidence_r11.json: actual job/run/artifact metadata, checksums and scope exclusions. Original workflow copies include 90-day retention. Prior raw evidence preserved.
- SHA256SUMS: current internal manifest. Run `sha256sum -c SHA256SUMS` from the package root. Historical manifests refer to historical versions of the changed files.

Rebuild PDF using `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice from package root. Historical Jupyter and Deepnote outputs are retained for reproducibility; no new Deepnote run in R11. External specialist jobs used GitHub standard runners. No arbitrary claim of complete physical validation or universal priority.
