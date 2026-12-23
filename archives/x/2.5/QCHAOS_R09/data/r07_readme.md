# QCHAOS R06 — slim cumulative research package

28 November 2026 KST. Baseline R01: no prior authority was supplied for this topic. This package includes the manuscript, source, figures, numerical data, exact executed external code, and status. The finite-qubit theorems are mathematical results; the calculations are floating-point checks, not experiments or interval proofs.

## Reproduction

Run from the extracted root with Python 3.10+ and NumPy, SciPy, Matplotlib, threadpoolctl. `python code/benchmark.py` regenerates the local CSVs, JSON and figures. The numeric table is frozen to the archived run; if rerunning on a different BLAS, small differences are expected. `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex` builds the PDF; alternatively run `pdflatex main.tex` twice. The figure PDFs and numeric table are required source dependencies. Verify the supplied files with `sha256sum -c SHA256SUMS.txt` before regenerating.

Deepnote: existing AQS R4 project CPU Basic machine; new notebook `QCHAOS R01 — operator growth and recovery (shared solver)`. Run IDs, status and stdout appear in data/deepnote*.json. The external exact-diagonalization code is `code/deepnote_benchmark.py`. The optional CVXPY attempt (`code/deepnote_decoder_sdp.py`) failed because the package was absent; no shared environment dependencies were changed. The replacement `code/deepnote_barrier.py` uses NumPy/SciPy only. The two external executions and local extension are distinct from interval certification. No empirical hardware data.

## R02 — 30 November 2026 KST (historical extension)
The manuscript now includes R02 general-channel recovery, exact Markov and Clifford recovery theorems, compatible infinite-volume locality, norm-normalized thermal bound, and exact commuting-model obstructions. R01 source/body and data are retained. The versioned R01 ZIP hash is preserved in data/r01_archive_sha256.txt; the old status is data/r01_status.md. The R02 PDF is superseded by the R03 cumulative PDF.

Run `OPENBLAS_NUM_THREADS=1 python code/r02_exact.py` to regenerate `data/r02_exact.json`, `data/r02_support.csv`, and `figures/r02_markov.pdf`. Integer/fraction calculations are exact; eigsh gap diagnostics and plot conversion are floating point. The separate GitHub workflow reference is in `code/github/pauli-twirl-reference-smoke.yml`; external execution metadata and an observed log excerpt are in data/r02_github*. The external runner verified the standard transition rule only. The author did not publish the research manuscript. Compile from this directory with `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex`; main.tex includes r02.tex. Verify all delivered files via `sha256sum -c SHA256SUMS.txt` before regenerating. No paid software is required.

## R03 — 1 December 2026 KST (historical extension)
The supplied R02 ZIP and its 36-entry manifest were verified. This 34-page cumulative manuscript retains the earlier research and adds exact weak-ETH concentration, a noncommuting obstruction to strong ETH, finite GUE SFF and sine-window error, transient random-circuit recovery, strict finite-dimensional thermal strip nonattainment and exact logarithmic fronts with finite-time perturbation control. See `STATUS.md` for the exact domains and unresolved questions.

From the archive root run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r03_verify.py` to reproduce the R03 results and figures. Exact checks use standard-library integers and fractions; numerical cross-checks use NumPy/SciPy and are not interval proofs. R03 required no new external solver invocation. R01/R02 historical external outputs remain intact. The table `data/r03_table.tex` records the delivered calculation. Compile `main.tex` using the command above. The single authority PDF is `main.pdf`; `r02.tex` and `r03.tex` are required source includes.

## R04 — 2 December 2026 KST (historical extension)
The R03 ZIP and all 50 internal manifest entries passed SHA-256 verification. The new manuscript retains all earlier derivations and calculation dependencies and adds R04's constructive results. The old status is preserved in `data/r03_status.md`. The current authority PDF is the single A4 45-page `main.pdf`; source includes `r02.tex`, `r03.tex`, `r04.tex`, all figures and table includes. The old PDF is intentionally superseded, not duplicated. The prior original ZIP remains a separate conversation artifact.

Reproduce R04 from the archive root:
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r04_verify.py
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
The script writes exact depth and spectrum enumerations, numerical Gibbs block and dressed OTOC checks, three-dimensional Monte Carlo samples, JSON and figure PDFs. The frozen table in `data/r04_table.tex` reports the delivered run. FFT filtering and stochastic trajectories are illustrative, not rigorous interval certificates. The analytic proofs use exact formulas, not the numerical fit. R04 required no professional external solver. No Deepnote or GitHub was newly invoked, and no private research was uploaded. R02's actual public reference-run record is retained. Read `STATUS.md` for the remaining general problems and restrictions.

## R05 (2 December 2026 KST)
Current cumulative authority: `main.pdf` (53 A4 pages), `main.tex` and `r05.tex`. Historical R04 status and manifest are archived under `data/`. The R05 proofs improve the Poisson-circuit directional cone, extend Haar-shell and spectral diagnostics, strengthen perturbation estimates and construct staggered-field ballistic leakage, give finite-window MSS control and arbitrary-precision fixed-budget non-Clifford synthesis. Overall PARTIALLY CLOSED; see `STATUS.md`.

Reproduce the new calculations locally from this archive root:
```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r05_verify.py > data/r05_local_run.log
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
The program uses the existing requirements. The result JSON distinguishes exact integer checks from floating-point checks. No new external professional solver was needed. Rebuilding outputs may change PDF metadata and the integrity manifest; check the delivered archive before rebuilding.

## R06 (9 December 2026 KST; current cumulative authority)
R05 archive and all 76 internal SHA-256 entries passed. R06 adds the directional limiting-speed and convex-hull results, spectral identifiability obstruction, explicit all-time disorder-averaged XY localization, high-temperature local analytic obstruction, finite exact decoder realizability and algebraic minimum-cost synthesis. The executable six-site ring logical blueprint is included. `main.pdf` is the 63-page A4 cumulative manuscript; `r06.tex`, earlier section includes, figure PDFs, tables and full code are retained. Status remains PARTIALLY CLOSED; see the precise scope in `STATUS.md`.

From the extracted root (verify before rebuilding):
```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r06_verify.py > data/r06_local_run.log
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r06_ring_blueprint.py > data/r06_ring_run.log
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
The new JSON, NPZ and NPY data contain seeded finite-time support trajectories, individual disorder-correlator samples, exact integer checks, numerical synthesis residuals and gate words for the ring blueprint. The delivered table reports the archived run. All analytical results are distinct from stochastic estimates; no new specialist solver was required, no new Deepnote/GitHub run, no hardware fabrication or formal certification. Prior numerical/solver outputs remain untouched. Rebuilds can change metadata or numerical roundoff; a rebuild does not automatically regenerate the delivered SHA-256 manifest.

## R07 (12 December 2026 KST; current authority)
R06 archive SHA-256 and all 95 internal manifest entries verified. R07 integrates a graphical biased-voter duality, an annealed OTOC shape theorem using the established Bramson--Griffeath theorem, improved exact rational speed bounds, Gaussian dephasing and rare-invariant-subspace certificates, an explicit nonquadratic conserved-density localized spin dynamics, and a computable strict interior high-temperature Schwarz--Pick bound. The existing six-qubit ring circuit blueprint and all earlier solver records remain preserved.

Current cumulative authority: `main.pdf` (71 A4 pages), `main.tex`, and all R02--R07 includes. To reproduce the R07 calculations from the root:
```sh
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/r07_verify.py > data/r07_local_run.log
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
The script writes exact rational certificates, individual numerical results, compressed raw input/output matrix arrays and the speed comparison figure. The elementary finite arithmetic is exact; matrix computations are floating point. The PDF source requires all prior includes, tables and figures. The initial LaTeX failure (cross-line scalable delimiter) is retained in `data/r07_latex_initial_failure.log`; the final build succeeds. All 71 pages were rendered; first and final montages were visually inspected. No new external solver or hardware execution; no upload to a public repository. See STATUS for the unresolved general problems. Earlier separate ZIPs remain unmodified.
