# EP R3 — cumulative authority status
**Date:** 2026-12-01 KST. **Author designation:** Han Jae Jun, Chungnam National University. **Overall: NOT CLOSED.** No peer review, formal proof-assistant verification, fabrication, or measurements claimed. All 28 checksum entries in the R2 archive passed before revision. Earlier evidence, results, code and historical status are retained. Only one cumulative authority PDF is included.

## Exact R3 results (within the specified mathematical classes)
- Unequal-survival two-ray tracking: sharp weighted geometric mean for all weights in [0,1], attainable finite generator with no independent speed/energy cap. For the R1 circular path, priority survival 75/98, simultaneous other survival 11907/31250, max-min and geometric mean 2/3, before common factor exp(-2 alpha T). No claim of an optimal arbitrary logical gate.
- Sharp passive endpoint transfer with bounded centered norm and integrated quadratic control cost. Exact minimum-energy rest-to-rest first-order-lag actuator pulse, including T^-3 fast switching cost. Exact circular two-knob loop energy and amplitude-cap time condition. Complete counterdiabatic actuator energy remains outside the circular loop cost.
- Exact global active-doublet narrowband stationary coherent-signal QFI rate under total probe-plus-pump number-flux budget and a stability margin. Unique positive shifted polynomial root, exact EP-optimal budget 4091/58 for margin <1. Not electrical watts, a full-spectrum optimum, nor all possible active devices.
- Exact displaced-thermal QFI with changing occupation; pure-loss fixed-number QFI upper bound min(N^2,N eta/(1-eta)) times generator width squared, exact NOON and product comparators. General lossy many-photon bound not claimed attained.
- Exact passive exponential-bath embedding and deterministic Markov error bound; separate saturating gain model with bounded injection and first-moment stability. No real gain material fitted.
- Dispersive Lorentz vector Maxwell energy identity; quantitative rank-two Riesz moment/degree EP certificate with explicit rational example: norm perturbation <=1/125, discriminant error <=3969/6215 <16/25, defect norm error <=882/6215 <1. For actual hardware, must establish the continuum resolvent error and cluster hypotheses.
- Ideal R1 TEM retuning envelope under illustrative independent log-amplitude loss variation +/-0.005: power coupling range 0.122400–0.202227 percent; assumed phase index 2 and phase trim +/-pi gives radius mismatch envelope 61.67 nm when other mismatches vanish. No fabrication tolerances or actual materials certified.

## Internal numerical verification
`r3_verify.py` executed locally: exact fractions, symbolic Lyapunov and derivative identities, Descartes coefficient signs, rational spectral certificate, quadrature, random bounded matrix diagnostics and plots. PSD determinant residual <=6.4e-15 on sampled grid; ordinary floating results not interval-certified. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. `r3_meep_audit.py` parses external log excerpts; it is not an FDTD solver.

## Actual external professional solver: GitHub Actions
Public generic 3D dielectric-annulus benchmark only; no unpublished manuscript/proof/private inputs sent. PR 111 unmerged; standard hosted ubuntu-24.04 runner; no paid runner requested.
- Run 46545723555 / job 142295804045 / SHA 9a4267a6cdd94e843849e17108004cd361fcf737: FAILURE, apt python3-meep missing, exit 100; no FDTD run.
- Run 46546010022 / job 142296792172 / SHA 13940a5abdedac598ae504fdb75728fb834e172d: SUCCESS, official conda-forge PyMeep installation, resolutions 10/14 and source-free window 45.
- Run 46546267111 / job 142297699240 / SHA a6bf05badf101188385fadf46f9a99142ba41e83: SUCCESS, full-vector FDTD resolutions 14/18/22, source-free window 150, 350 samples each. 126.8701 seconds simulation runtime. Python 3.12.16, PyMeep 1.35.1 (nompi build), NumPy 2.5.5. Retained log excerpts and parsed JSON; raw fit errors not continuum bounds. Positive imaginary-frequency fits persisted: 5, 4, 3 for resolutions 14, 18, 22. No certified EP, no converged pole matching. Distinct generic dimensionless geometry, not the R1 50-micrometer device.
- Links: https://github.com/jpk5jm748g-hash/miracle-solver/pull/111 ; https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46546267111 . R2's historical GitHub smoke test remains distinct. No new Deepnote connection or execution.

## Remaining obligations (not closed)
1. Real dielectric dual ring: material dispersion and cross section, coupler, ports, physical backscatter and geometry; measured constitutive/actuator parameters; validated PML and mesh resolvent error, isolated complex-pole cluster, nonzero defect and EP tuning. FDTD execution alone does not close this.
2. Joint finite-bandwidth, finite-amplitude, pump and electrical energy optimization over actual actuator controls; arbitrary lossy multi-photon and full-spectrum active sensor optimum, nonlinear gain and non-Markovian experimental fit.
3. Device fabrication, independent calibration/noise and efficiency measurements, peer review and formal certification if required. No unconditional 100% efficiency under unspecified resources.

## Reproduce
First verify archive: `sha256sum -c SHA256SUMS.txt`. Historical R1/R2 scripts remain as listed in R2_STATUS.md. New local reproducibility:
```
OPENBLAS_NUM_THREADS=1 python r3_verify.py > r3_verify.log
python r3_meep_audit.py > r3_meep_audit.log
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
The GitHub workflow is included in `github_meep_workflow.yml` (final refined configuration); exact earlier versions in linked commits. Install PyMeep in a conda-forge environment; use actual runner logs to verify external execution. Floating diagnostics can vary by library version. Archive checksums certify supplied bytes, not mathematical validity. Keep historical evidence intact when regenerating results.
