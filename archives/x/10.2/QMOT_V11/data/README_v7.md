# QMOT V7 cumulative research package

Single English A4 manuscript, Han Jae Jun (author and affiliation retained from the prior manuscript). This archive preserves the V1–V6 proof sections and cumulative supporting files. New V7 sections distinguish analytically proved reduced-model results, numerical corroboration, interval certification and executed external solver results. No physical 100% efficiency or complete universal thermal-channel solution is claimed.

- `manuscript.pdf` / `manuscript.tex`: cumulative authority manuscript and LaTeX.
- `code/verify_v7.py`: independent-terminal joint noise/band optimum, finite-time pump model, rate, scalar TE slab and thermal interface numerical values.
- `code/certify_pump_v7.py`: interval amplitudes plus exact integer spectral enclosure.
- `code/pump_damped_v7.py`: local sparse adjoint Lindblad effect for fixed pulses and pump loss.
- `code/fit_fig2f_v7.py`: local fit of transcribed public figure source data.
- `code/github_public_workflow_v7.yml`: actual public-only solver workflow (standard test + source audit). `data/github_solver_status_v7.json` and `data/github_solver_log_excerpt_v7.txt`: actual execution metadata/log excerpts.
- `data/channel_certificate_v7.json`: model-specific results and status, not experimental process tomography.
- `figures/`: cumulative vector schematics and fit figures. No fabricated manufacturing mask.
- `STATUS.txt`: scope and open obligations; historical statuses in `data/`.
- `SHA256SUMS.txt`: current archive payload manifest (excludes itself).

Reproduction from this directory: install `requirements.txt` in a local environment; run the four V7 Python scripts above, and compile `pdflatex manuscript.tex` twice. The GitHub-only external workflow is separate; no unpublished V7 content was uploaded. To verify the archived package prior to regeneration: `sha256sum -c SHA256SUMS.txt`. All rates in code tagged MHz are angular rates divided by 2π unless noted. V6/earlier historical status passages in the manuscript are versioned records and superseded by later executed evidence.
