# Collective Quantum Radiation — R04 SLIM CUMULATIVE

Date: 2026-12-02 KST. Latest cumulative English manuscript, 53 A4 pages.

## Contents and reproduction
- `Collective_R04.pdf`, `Collective_R04.tex`: latest complete manuscript.
- `r04_certificate.py`, `r04_certificate.json`, `r04_certificate.log`: exact rational film and finite-memory cycle certificate. Uses `slab_certificate.py` interval classes. The first naive version timed out; the included version uses outward rounding and passed.
- `verify_r04.py`, `r04_verification.json`, `r04_run.log`: independent numerical Maxwell interface, Poynting integral, three-mode Gramian/ODE and fidelity diagnostics.
- Figures `r04_film.pdf`, `r04_fidelity.pdf` and all prior manuscript figures; historical R01–R03 results and code.
- `STATUS.md` and `SHA256SUMS.txt`: current disposition and file hashes. `R01_*`, `R02_*`, `R03_*` historical manifests/status reports refer to historical editions.

From the extracted directory, validate `sha256sum -c SHA256SUMS.txt` before running any commands that regenerate output. Then run `python r04_certificate.py`, `python verify_r04.py` (dependencies in requirements.txt). Compile `pdflatex -interaction=nonstopmode -halt-on-error Collective_R04.tex` twice (or three times to stabilize the TOC). The old scripts can regenerate their own outputs; see historical README/status. Regenerated figure bytes and hashes may differ between environments. Exact mathematics is independent of plotting.

No physical measurement data supplied. The nominal gold fit, localized harmonic source and finite-memory cycle are distinct models. No R04 external GitHub/Deepnote run was needed or claimed. Global physical device: NOT CLOSED.
