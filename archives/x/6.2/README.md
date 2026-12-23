# Universal Many-Body Integrated QED — R10
13 December 2026 KST. Cumulative research archive, NOT CLOSED globally.

- `main.pdf`: 93-page English cumulative manuscript (R1–R10).
- `main.tex`, `r10.tex`, `blueprint_r10_body.tex`: LaTeX source, with all earlier source sections/assets retained.
- `blueprint_r10.pdf`: updated functional timing/optical port blueprint, not fabrication mask.
- `verify_r10.py`, `results_r10.json`, `verification_r10.log`: four new verification groups; exact rational capacity brackets, floating model checks elsewhere.
- `failed_broadcast_r10.log`: initial broadcasting error retained; corrected script passes.
- `STATUS.txt`: precise scope and blockers; `STATUS_R9.txt`, `README_R9.md`, `SHA256SUMS_R9.txt`: prior metadata.
- `input_integrity_r9.log`: independent validation of all 71 R9 payload hashes.

Reproduce new results with `OPENBLAS_NUM_THREADS=1 python verify_r10.py` (environment versions in JSON and requirements_r10.txt). Compile `pdflatex -interaction=nonstopmode -halt-on-error main.tex` three times and separately compile `blueprint_r10_standalone.tex`. Verify archive payloads with `sha256sum -c SHA256SUMS.txt`. Historical checksum manifests refer to their historical versions, not all current mutable files. No nested historical ZIPs, no external solver runs, no remote storage actions. All optical design values are reference-model targets, not measured or Maxwell-certified material parameters.
