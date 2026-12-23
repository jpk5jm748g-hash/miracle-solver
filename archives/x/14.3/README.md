# Optical Refrigeration R04 — SLIM CUMULATIVE
Date: 2026-12-02 KST. Authority: manuscript.pdf and manuscript.tex (36 A4 pages). R01–R03 proof sections and all prior numerical/certificate data preserved. Current archive has no obsolete manuscript PDFs or compiler caches.

## R04 additions
- `r04_certify.py`, `.json`, `.log`: 45-digit outward interval certificate for continuum existence and enclosure theorem, reference balance signs, pump and detuned ideal servo budget. The proofs are in manuscript section 14. This is not a mesh residual substituted into the continuous equation.
- `r04_benchmark.py`, `.json`, `.log`: derated 1550-W circulation numerical FV rerun; ordinary floating point. R03 exact candidate array and certificate preserved.
- `r04_optics.py`, `.json`, `.log`: 60-digit exact planar Maxwell formula evaluation and independent Poynting integral, synthetic Purcell selective escape threshold, far-field blackbody exchange calculation. No physical optical tensor fitted.
- `R03_STATUS.md`, `R03_BASELINE_SHA256SUMS.txt`: historical baseline status/manifest. Earlier R01 and R02 status and manifests also preserved. `STATUS.md`: current scope and blockers. `SHA256SUMS.txt`: current file integrity.
- Prior `solver.py`, `verify.py`, `plot.py`, `r02_solver.py`, `r02_interval.py`, `r03_solver.py`, `r03_certificate.py` and their outputs/figures retained. `github_status.txt` and the prior Z3 workflow record are historical, not a new external run. `deepnote_status.txt` historical failure.

## Reproduction
Verify archive before modifying its outputs:
```
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
python r03_certificate.py
python r04_certify.py
python r04_benchmark.py
python r04_optics.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Earlier calculations may be rerun independently from scripts listed in the prior status documents. Re-running overwrites some logs/JSON files and may change bytes across environments. The current SHA manifest authenticates the supplied archived bytes, not independently rebuilt PDFs. If any numerical certificate assertion fails, investigate rather than widening its tolerance. All R04 calculations executed locally. No new specialist external run or experimental result is claimed. Actual nonlinear full-vector material/cavity input and hardware performance remain unverified.

## R05 reproduction (2026-12-03 KST)
R01–R04 instructions above are historical. The latest single cumulative manuscript is `manuscript.tex` / `manuscript.pdf`. Reproduce R05 in this directory after installing `requirements.txt`:

```sh
python r05_blueprint.py
python r05_gain_interval.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r05_solver.py beam
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r05_solver.py modes
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r05_solver.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r05_root.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r05_coupled.py
OPENBLAS_NUM_THREADS=1 python r05_escape.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
sha256sum -c SHA256SUMS.txt  # check before rerunning; generated files may differ by platform/metadata
```

`r05_beam_results.json`, `r05_modes.json`, `r05_roots.json`, `r05_coupled.json`, `r05_coupled_field.npz`, `r05_robust.json`, `r05_escape.json` and the gain interval record contain executed results; `r05_*.log` contain run output. `R04_STATUS.md` and `R04_BASELINE_SHA256SUMS.txt` preserve the baseline status and manifest. The PDF includes the functional blueprint and new figures; the separate blueprint PDF is provided for independent inspection. No earlier complete manuscript PDF is duplicated. See `STATUS.md` for scope and actual remaining work. No new external execution; no Deepnote.

## R06 (2026-12-12 KST)
The authoritative cumulative manuscript is `manuscript.tex` / `manuscript.pdf` (49 pages). R05 proof sections and numerical data remain; header, abstract, conclusion and data availability updated. `R05_STATUS.md` and `R05_BASELINE_SHA256SUMS.txt` preserve historical verification and hashes.

Reproduction (after checking SHA256SUMS.txt and installing requirements.txt):
```
python r06_blueprint.py
python r06_certificate.py > r06_certificate.log
OPENBLAS_NUM_THREADS=1 python -u r06_solver.py > r06_run.log
python r06_vector.py > r06_vector.log
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The code evaluates an ideal uniform coupled image relay, exact dyadic attenuation interval brackets, corrected R05 nonuniform finite-volume cases, ideal pupil bounds and a stratified anisotropic TE/TM Maxwell benchmark. JSON, logs, field NPZ arrays, figures and environment record are preserved. The R06 section is embedded in manuscript.tex. Reproducing numerical results may change binary/log bytes; supplied hashes authenticate archived files. STATUS.md is authoritative on scope. No new specialized external run or measured specimen data claimed. Global status OPEN.

## R07 reproduction (2026-12-14 KST)
Latest authority: `manuscript.pdf` / `manuscript.tex` (57 A4 pages). Verify current SHA256SUMS before rebuilding. Ordinary local computation; no external solver dependency beyond listed libraries. In archive directory:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python r07_blueprint.py
python r07_transport.py
python r07_coupled.py
python r07_more.py
python r07_root_certificate.py
python r07_bounds.py
python r07_vector.py
python r07_figures.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
`r07_root_certificate_v1.*` and `r07_root_center_*_v1.npz` retain first failed interval attempt. Successful R07 centers include preconditioners and Schur-complement bounds. `r07_root_certificate.json` and `r07_bounds.json` are the principal new certificates; `r07_coupled.json` retains exact rational renewal residuals and all numerical results. `r07_kernel_*.npz` stores original integer counts and seeds; `r07_more.json` retains independent increased-sample trial, and `r07_coupled.json` retains the initial inconclusive trial. `r07_vector.json` is independent linear planar vector benchmark. New and previous raw data and code are retained. Rebuilt bytes can differ by environment; do not confuse file hashes with proof of physical results. The R06 manifest and original README/STATUS are archived under versioned names. All research inputs are synthetic unless explicitly identified as literature context. See STATUS for precise scope and open obligations.
