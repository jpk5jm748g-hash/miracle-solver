# QMOT V8 cumulative research package

English A4 manuscript, author and affiliation retained from the original V7. V1–V7 proof sections and historical data are retained. V8 adds certified higher-order low-noise chains, a one-hot-mode area converse, shared finite-pump logical erasure theory, damped-pump control results, thermal multirail coding, unconditional qualification, and an executed generic full-vector open ring benchmark. These are model-level results, not a claim of experimental realization.

- `manuscript.pdf` / `manuscript.tex`: single cumulative manuscript and LaTeX.
- `code/verify_v8.py`: exact rational band certificates, thermal multirail calculations, and pump-loss ODE cross-checks.
- `code/plot_v8.py`: spectrum and shared-pump functional schematic.
- `code/github_public_workflow_v8.yml`: actual public standard solver workflow; prior versions retained.
- `data/results_v8.json`, `data/channel_certificate_v8.json`: calculations and scoped model certificate.
- `data/github_solver_status_v8.json`, `data/github_solver_log_excerpt_v8.txt`: actual external execution IDs, versions, results and failure record.
- `figures/`: previous figures plus V8 chain spectra and editable shared-pump schematic. No foundry-ready mask.
- `STATUS.txt`: precise closure and open obligations.
- `SHA256SUMS.txt`: current archive manifest, excluding itself. Historical manifests refer to prior payloads.

Reproduce from this directory: install `requirements.txt`; `OPENBLAS_NUM_THREADS=1 python code/verify_v8.py`; `python code/plot_v8.py`; `pdflatex manuscript.tex` twice. Use the GitHub-only external workflow for QuTiP and Meep tests. Verify archive prior to regeneration with `sha256sum -c SHA256SUMS.txt`. Angular rates divided by 2π in MHz unless explicitly noted. No raw experimental shots, material-specific full-wave solution, or exact unrestricted thermal capacity is claimed.
