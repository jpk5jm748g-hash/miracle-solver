# GHD R10 — cumulative research package
14 December 2026 (KST)

**Scope:** one integrated English manuscript, R01--R10, and all historical numerical sources and raw data. The original finite-c interacting quantum kinetic-to-fluid target is not closed. The R10 section numbers 61--66 include full measurable Pauli-blocking classification, exact finite-volume density-mode form factors and truncation inequalities, the matrix spectral target law, the actual positive Gaussian measurement continuous-path theorem for the prepared unperturbed hard-core continuum state, and equilibrium shock entropy compatibility.

## Reproduce the R10 computations
From the extracted `GHD_R10` directory:
```
python -m pip install -r requirements.txt
python code/verify_r10.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The numerical script overwrites only its own R10 result files and figures. The supplied outputs are ordinary floating-point diagnostics; proof text supplies analytic bounds. The supplied archive manifest checks the original shipped files, not byte identity of a rebuilt PDF or newly regenerated environment-dependent plots. Verify the original before rerunning: `sha256sum -c SHA256SUMS.txt`. No external solver was used; no Deepnote. Prior interval and other scripts are preserved as originally provided. Requirements are inherited and actual R10 execution versions are in `results/verification_r10.json`.

- `manuscript.pdf`: 110-page integrated paper; `manuscript.tex`: full source, no separate supplement.
- `code/verify_r10.py`: reproducible new diagnostics.
- `results/verification_r10.json`, `results/r10_*.csv`, `results/run_r10.log`: original numerical outputs.
- `results/r09_to_r10_hash_audit.log`, `results/r10_historical_identity.log`, `results/render_audit_r10.txt`, `results/latex_pass*_r10.log`: audits.
- `STATUS.md`: authoritative present scope followed by historical ledgers.

No full-closure or empirical-confirmation claim. The previous research data are not pruned. No duplicate ZIPs are nested.

---
## Historical README (preserved verbatim)
# GHD R09 — cumulative research package (2026-12-13 KST)

Single English manuscript `manuscript.pdf` (98 A4 pages) and source `manuscript.tex`; R01–R08 retained. R09 adds endpoint-free stationary rigidity, positive-entropy positivity, strong-cluster convergence criterion, second-order actual fixed-volume quantum dynamics, and Gaussian measurement energy control. See `STATUS.md` for exact scope and remaining obligations. Original target NOT CLOSED.

From this directory, before regenerating any files:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r09.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The script reproduces the new numerical diagnostics, two plots, JSON and CSV files. `results/run_r09.log` records the actual run. Numerical matrix projection and quadrature are not certificates of continuum or microscopic limits. No specialized external solver or GitHub execution needed for these calculations; no Deepnote. No new experimental data comparison. Historical README follows.

---
# GHD R08 — cumulative research package (2026-12-04 KST)

Single cumulative English manuscript: `manuscript.pdf` (88 A4 pages); LaTeX source `manuscript.tex`. R01–R07 historical proofs, data, scripts, figures and logs retained. R08 adds exact nonlinear high-momentum persistence, no common relaxation time at fixed ordinary invariants, optimal weighted linear semigroup order, fixed-density Bethe parity counterexample, necessary Cauchy spectral law, and explicit nonlinear ordinary Euler equilibrium flux/shock mechanism. Original finite-c microscopic target NOT CLOSED. See `STATUS.md` for exact scopes.

From the package root, verify and reproduce:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r08.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The R08 script produces JSON, CSV, figures and printed diagnostics; the archived `results/run_r08.log` records the actual run. The loss values are initial quadrature checks, survival/entropy values are analytic bounds, and the Euler solution is an exact characteristic benchmark before shock. No nonlinear full microscopic quantum time simulation or certified interval arithmetic was performed. No specialized external solver was needed for these calculations. GitHub and Deepnote were not used. The historical README follows for earlier reproduction instructions.

---
# GHD R07 — cumulative research package (2026-12-02 KST)

Single authoritative English manuscript: `manuscript.pdf` (81 pages), source `manuscript.tex`. R01–R06 proofs, numerical codes, figures, datasets and logs are retained. R07 adds full-line polynomial coercivity for the actual hard-core Born form, finite heat inverse forms, scalar diffusive envelopes, global homogeneous nonlinear well-posedness, exact thermal memory, conserved root-measure concentration and quantum increments. See `STATUS.md` for all remaining obligations. Original interacting microscopic target NOT CLOSED.

Reproduce the new floating-point diagnostics from the package root:

```
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r07.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

`results/verification_r07.json`, `r07_inward_channels.csv`, `r07_heat_envelope.csv` and `run_r07.log` record the actual run. `figures/r07_inward.pdf` and `figures/r07_heat.pdf` are generated by the new script. `sha256sum -c SHA256SUMS.txt` verifies the delivered package before any regeneration. Numeric tests are not interval certificates or experimental measurements. No external solver job was required or run. The earlier README follows verbatim for historical reproduction instructions.

---
# GHD R06 — cumulative research package

Author: Han Jae Jun, Chungnam National University. English manuscript; 1 December 2026 (KST).

- `manuscript.pdf` / `manuscript.tex`: one cumulative R01–R06 authority manuscript (69 A4 portrait pages), R06 sections appended, historical results retained.
- `code/verify_r06.py`: new compact-velocity continuum-shell Galerkin check, normalized Euler illustration, finite-c generalized-source TBA check, ordered multitime quantum determinant and fixed-regulator Duhamel-remainder check.
- `results/verification_r06.json`, `results/r06_*.csv`, `results/run_r06.log`: actual newly executed checks and parameter records.
- `STATUS.md`: authoritative scope and unresolved proof ledger, including older ledgers.
- `SHA256SUMS.txt`: hashes of all members except itself.

## Reproduce new R06 calculations

From the extracted package with the listed dependencies installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r06.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The new calculations are floating-point benchmarks, not interval certificates, and Ritz values are not continuum lower gap bounds. No GitHub job or specialized external solver was required. The original finite-c quantum kinetic and nonlinear fluid limit remains NOT CLOSED.

---
## Historical R05 README (retained)
# GHD R05 — cumulative research package

Author: Han Jae Jun, Chungnam National University. English manuscript, 1 December 2026 (KST).

- `manuscript.pdf` / `manuscript.tex`: single cumulative authority manuscript; R01–R04 retained, R05 results appended, R05 abstract and header.
- `code/verify.py`, `code/verify_r02.py`: baseline checks, rerun in R03. The regenerated JSON data agree exactly with the R02 archived JSON.
- `code/verify_r03.py`: full-line TBA numerical test, symmetrizer and small-data Euler tests, finite-regulator nonresonance example.
- `code/certify_form_factor.py`, `code/certify_resonance.py`: exact rational root-sign certificates and 40-digit interval quadrature for the specified nonresonant and exactly resonant interacting Bethe matrix elements.
- `code/verify_r04.py`: actual finite-density Bethe backflow, charge errors, dressed velocity, connected shift and lognormal moment checks; synthetic spectral-window illustration.
- `code/verify_r05.py`: exact integer resonance polynomial, independent projected Fock-space force decomposition, thermal force mesh sums, coarea quadrature, loss integral and anti-Wick covariance benchmark.
- `results/`: machine-readable results, certificate JSON with exact rational brackets, CSV and run logs.
- `figures/`: all source figures; `STATUS.md`: scope and proof ledger; `SHA256SUMS.txt`: all package member hashes excluding itself.

## Reproduction

Run from the package directory. The interval scripts may require more time than the ordinary numerical checks.

```bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python code/verify.py
OPENBLAS_NUM_THREADS=1 python code/verify_r02.py
OPENBLAS_NUM_THREADS=1 python code/verify_r03.py
OPENBLAS_NUM_THREADS=1 python code/certify_form_factor.py
OPENBLAS_NUM_THREADS=1 python code/certify_resonance.py
OPENBLAS_NUM_THREADS=1 python code/verify_r04.py
OPENBLAS_NUM_THREADS=1 python code/verify_r05.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

Check `sha256sum -c SHA256SUMS.txt` before regeneration. On macOS use `shasum -a 256 -c SHA256SUMS.txt`. Ordinary floating-point results may vary by platform. The interval computations certify the displayed strict decimal enclosures using mpmath.iv and analytic quadrature/truncation bounds; they are not a formally verified implementation of interval arithmetic. No external solver or experimental data fitting was performed. The paper identifies public literature data and the repository link, but repository retrieval failed. Overall interacting quantum limit remains NOT CLOSED.

R04 uses analytical proofs and local floating-point tests. Previous scripts and outputs were preserved and their original member hashes verified, not rerun in this pass. No GitHub or other external solver was needed or used. No formal machine proof or new experimental data fit is claimed. See STATUS.md for scope.

R05 chooses the exactly accessible Tonks–Girardeau endpoint, with finite-c continuation only at fixed N,L, and prepared quasifree states for continuum Euler. It proves an actual unperturbed force spectrum at the hard-core endpoint, not the perturbed Markov limit. See STATUS.md for unresolved finite-c and weak-coupling limits. New checks are ordinary floating point except for exact integer polynomial verification. No specialized external solver or GitHub run was required.
