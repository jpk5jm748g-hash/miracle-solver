# Rigorous Macroscopic Quantum Optomechanics — R9 cumulative package (2026-12-12 KST)

Authoritative entry point: `main.pdf` and `main.tex`. R9 retains the R1–R8 proof text and historical data, with an updated abstract and front matter. R8 metadata, abstract and hash manifest are separately preserved. No previous ZIP is nested inside this package.

R9 adds an eight-period single-spin echo, direct momentum-kick gas/noise calibration, a finite CORPSE pulse error theorem for a moving noisy oscillator, unconditional visibility and parity-cat fidelity certificates, a prescribed apertured permanent magnet boundary solution, and a finite ideal preparation-time bound. The new geometry is a functional and analytic blueprint, not an engineered device. The chosen pressure, diffusion, spin, trap and microwave parameters are synthetic targets, not experimentally verified. R9 does not remove the equilibrium bath obstruction of R8. The reference 99% visibility is a theorem for the stated effective harmonic, Pauli and independent-noise model only.

## Reproduce
- `python -m pip install -r requirements.txt` (the local environment used is recorded in results/logs; no external service needed).
- `python verify_r9.py` regenerates `r9_results.json` and `r9_echo.pdf` and checks exact Fraction inequalities and floating cross-checks. The fixed `r9_results.tex` is the conservative rounded snapshot in the manuscript.
- Historical scripts: `python verify.py`, `python interval_verify.py`, `python verify_r2.py` through `python verify_r8.py`. They were rerun in a separate copy, preserving archival output bytes.
- `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice or until references stabilize.
- `sha256sum -c SHA256SUMS.txt` checks the distributed snapshot before reproduction. Regenerating figures/PDFs can change metadata and hashes.

No GitHub/Deepnote, no external specialist solver, no experimental measurements or independent formal proof checker. Exact inequalities and floating checks are clearly distinguished. See STATUS.txt and the final manuscript audit for open physical requirements.
