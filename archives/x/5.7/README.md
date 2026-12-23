# MOTT UF R14 — cumulative authority manuscript and reproducibility archive

Han Jae Jun | Chungnam National University | 26 November 2026 (KST)

This archive extends R1–R7 with R8 in a single authority manuscript. Source R7 ZIP SHA-256: `f9d364e5653fe0937bcc24adebbc5abfd64444802f908da40c5e168eab84c886`. All 86 source payload hashes were checked; the prior status ledger is retained in `results/R7_STATUS.md`. R6 ZIP SHA-256: `2e71b06ea716ef1d35bbc36b236312a77460ae5da32ac786a4871ac1486f6d39`. All 67 R6 payload hashes were checked; 63 prior payload files are unchanged. The prior STATUS ledger is retained in `results/R6_STATUS.md`. No previous manuscript PDF duplicate is bundled.

## Retained R6 results

- Uniform finite-delay local thermodynamic-limit theorem (bounded intersite links with local Holstein oscillators); not an asymptotic dc or bulk phase theorem.
- Exact oscillator truncation defect and convergent analytic Dyson tail, and general finite-dimensional convex energy frontier.
- Half-filled rings L=4,6,8 and twisted periodic 2×2×2 cube with 8 electrons, including one selected vibrational mode and M=3,5,7 cutoffs (largest dimension 34,300). A length-two torus retains both directed physical links; static twists are pi/2 in every direction. This is not a full local-phonon material or a multi-size three-dimensional sequence.
- Resonant 9-point scan, coherent cube probe tangent vs independent finite difference, same-energy symmetry-matched Gibbs discrimination, and specified reversible ring bath recovery.
- Exact integer interval-Taylor certification of the stored R5 decimal waveform, with rigorous analytic remainder and physical-norm accumulation. Final state error <= 1.152e-11; kinetic excess <= 2.053e-13 in units t_h=1. The earlier ODE estimate is a floating-point diagnostic. Exact decimal target, not exact R4 Gaussian final-state equality.
- Physical field-squared functional, gauge-dressed local photoemission sum rule and thin-sheet Maxwell handoff; no material fit or device efficiency claim.

## New R7 results

- Exact uniform atomic-limit charge gap U_eff, finite-volume perturbation bound, and boundary-energy estimate. A positive uniform nonzero-hopping gap is not obtained.
- Thermodynamic limit of the Abel-regulated response for each strictly positive resolution, explicit polynomial-time LR tail, and sufficient signed-spectral dc criterion. The latter is conditional; stationary bulk dc positivity has not been proved.
- Exact all-mode total occupation cutoff and sharper expectation-error bound, with a 115,830-dimensional half-filled spinless two-orbital cube, eight local phonons, orbital-swap seam and Gaussian-windowed pulse. Separate model from the spinful R6 cube; common electronic state times oscillator vacuum, not the coupled ground state.
- R7 reduced-field shaped protocol: field functional 2.254827785036007 versus R5 1467.4358019797346, with relaxed kinetic ceiling. Exact rational field ratio 650.79728559239; certificate target error <= 4.254e-8 and kinetic excess <= 0.018999865306. Existence and lower bound for the constrained local-field problem; global optimum not proved.
- Exact thin-sheet Maxwell inverse field/incident-energy ledger and one-sided absorption bound; two-sided matching condition. No material calibration or fitted experimental data.

## New R8 results

- Exact independent-dimer uniform charge gap sqrt(U^2+16 t_d^2)-2 t_d, nonzero hopping within each dimer; not the homogeneous cubic model.
- Exact stationary pure Hubbard eta-pair tower per-site Drude atom 4 t_h^2/U at half filling, local thermodynamic state and Abel limit. This is a known special-state mechanism, derived and independently checked here; no Gaussian preparation theorem or regular finite dc proof. Stationary Cesaro subsequential states of pure electronic post-pump dynamics exist by weak-* compactness.
- Spinful all-eight-local-phonon-mode cube with 44,100 projected states; two integration precisions, explicit energy ledger, and an independent a posteriori unitary-defect enclosure combining integer scalar interpolation and conservative IEEE binary64 normwise error estimates. With the analytic R7 infinite-occupation bound the exact common-candidate pumped-minus-unpumped doublon difference is enclosed by [0.01784,0.01821] in this finite lattice and stated arithmetic model. Not an interval certification of the work quadrature, or an interacting electron-phonon ground-state initialization.
- Exactly certified 80-linear-interval waveform, F=1.7021508058335173, target tolerance 1e-6 and kinetic ceiling .019; 24.5108% less local field-squared cost than R7. Iteration-limited optimization is a feasible witness, not an optimum claim. Exact bracket [.04156905062539,1.70215080583352] and a convergent finite-grid lower-bound hierarchy for the specified H1 control class; exhaustive grid enumeration not executed. A 40-linear-interval trial was rejected for its higher cost.
- Exact incident-fluence functional and measurement error identities, and dimensional comparison with the published 45-nm VO2 experiment (DOI 10.1038/s41467-025-58895-z). No material fit or efficiency certification.

## Reproduction

Python 3.10+, NumPy, SciPy, SymPy and Matplotlib. Run from this directory:

```bash
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python verify_mott.py --out results
python verify_r2.py --out results
python verify_r3.py --out results
python verify_r4.py --out results
python verify_r5.py --out results
python verify_r5_control.py --out results --sub 48
python verify_r6.py --out results
python verify_r6_resonance.py --out results
python verify_r6_recovery.py --out results
python certify_r6_control.py --out results
python verify_r7_transport.py
python verify_r7_multimode.py
# Verify the supplied R7 decimal nodes BEFORE any regeneration:
python certify_r7_control.py --out results
# Optional deterministic regeneration / numerical replay (overwrites R7 nodes):
python verify_r7_control.py
python certify_r7_control.py --out results
# R8 reference, spinful and defect tests; control certificate uses archived nodes:
python verify_r8_bulk.py
python verify_r8_spinful.py
python certify_r8_spinful.py
python certify_r8_control.py --out results
# Optional regeneration (overwrites R8 nodes; optimizer may stop at iteration cap):
python verify_r8_control.py
python certify_r8_control.py --out results
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The R5 waveform can optionally be regenerated with `verify_r5_control.py --out results --optimize --sub 48`. If regenerated nodes differ, the R6 certificate should be rerun for those exact decimal nodes. The supplied R6 certificate certifies the archived nodes, not an arbitrary optimizer output. All four R7 scripts were executed successfully in this pass, including the optional optimization and exact certificate. Prior R1–R6 results and execution logs are retained and hash-verified, not represented as newly rerun. All numerical results are floating-point diagnostics except the stated exact rational/interval control certificates and analytic bounds. The multimode electronic observable bound concerns the exact projected solution, not the ODE discretization error.

`STATUS.md` records the exact proof and model handoffs. `CHECKSUMS.sha256` checks every bundled payload, excluding itself. `results/` contains exact certificate JSON, numerical JSON/CSV, eighteen figures, and execution logs. The manuscript is A4 portrait, 50 pages. All five new R8 programs were executed; the spinful defect test was rerun after adding the explicit initialization check. Prior R1–R7 results are retained and hash-verified rather than all re-executed in this revision. R8 scalar intervals and finite-control certificates are exact; the separate spinful defect certificate uses the stated binary64 operation-count assumptions, rather than full vector integer intervals. No external experimental data have been claimed as fitted.

## R9: complete coupled finite-cube ground and transport refinement (26 November 2026)
All R8 payloads were checked against the original SHA-256 manifest. The sole current manuscript is the R9 PDF and LaTeX source. The R8 status is preserved in `results/R8_STATUS.md`.

From this directory, after installing `requirements.txt`, execute in this order:

```sh
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python verify_r9_ground.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python certify_r9_ground_dynamics.py
OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python verify_r9_bounds.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The first program recomputes a 4900-dimensional electronic spectral isolation using rank-one positivity tests and block Cholesky residuals, a 44100-dimensional coupled projected ground candidate, full two-phonon boundary residual, and the charged-sector bounds. The dense residual tests require sufficient memory (several arrays of order 4900 squared, in addition to Python libraries). `results/r9_ground_candidate.npy` is the archived binary64 candidate; it is regenerated by the first command, so its numerical bytes may depend on BLAS/library versions. The second program reuses the R8 polynomial-defect method for the new candidate, not the old vacuum product, and certifies the coarse full-space excitation interval. The third script uses rational upward bounds and the sharper electronic-observable truncation estimate, and checks the exact cyclic-control polynomial identities and two-resolution spectral estimator. The resulting finite-cube interval is [.0177673,.0182779]. The relevant arithmetic assumptions are in the code and R9 sections; no unconditional all-integer eigensolver or material fit is represented. The original R8 control witness remains the upper bound; R9 raises only the global lower bound.

R9 execution logs and JSON results are in `results/`; these three scripts were executed in the R9 session. R1--R8 source and historical logs were retained and hash-verified, not all reexecuted in R9. The PDF has 54 A4 pages, and all were rendered and checked for edge overflow. The open homogeneous bulk-gap, post-pump stationary/regular-dc response, numerical global optimum, and material calibration interfaces are listed in STATUS.md.

## R10: geometric control bound and defect/transport interfaces (27 November 2026)
The R9 input manifest was verified in full. Its status is preserved in `results/R9_STATUS.md`. New local executions:

```sh
OPENBLAS_NUM_THREADS=1 python verify_r10_control.py
OPENBLAS_NUM_THREADS=1 python verify_r10_bulk_transport.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The first program uses rational inertia and residual checks at 201 half-angle nodes in the exact R5 basis, with floating proposals only, and proves a rational global control lower bound. The second checks the defect-conserving reference Fock construction on a small cycle and the three-resolution kernel algebra; its diagonalization and illustrative decimal values are floating diagnostics, with the general inequalities proved analytically. The previously archived feasible waveform remains the upper bound. Neither script computes the homogeneous full-model gap or the post-pump bulk regular dc response. R10 does not rerun all old scripts; their records and data are preserved. All current payloads have SHA-256 entries in CHECKSUMS.sha256.

## R11: full-model comparison, high-order transport filters, control lower bound, and public experimental data (30 November 2026 KST)
R10 input: `MOTT_UF_R10_SLIM_CUMULATIVE_20261127.zip`, SHA-256 `ea890be033ebf4dfc6873228f5b1bfb9fda8265da6026c7df6a7b7f97864c134`. All 126 previous payload hashes matched; archived audit in `results/r11_prior_checksum_audit.log`. The R10 proof ledger is preserved in `results/R10_STATUS.md`. New local executions (historical scripts are retained, not all rerun):

```sh
OPENBLAS_NUM_THREADS=1 python verify_r11_control.py
OPENBLAS_NUM_THREADS=1 python verify_r11_bulk_transport.py
python plot_r11_vo2.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The local verification includes exact rational finite-ring certificates, algebraic filter identities, small Fock-space checks and numerical illustrations. General infinite-volume statements are analytic, not obtained by numerical extrapolation. The new field-cost lower bound is 0.111; the previously archived R8 feasible upper witness is unchanged. No new waveform is claimed. See `STATUS.md` for the remaining open interfaces.

Actual external data processing: public GitHub Actions standard hosted runner, [successful run 46384183553](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46384183553), commit `37ca62974a1f608a29cf9830bd0b5f61192f792c`, [PR #86](https://github.com/jpk5jm748g-hash/miracle-solver/pull/86), open/unmerged. [Exact successful workflow source](https://github.com/jpk5jm748g-hash/miracle-solver/blob/37ca62974a1f608a29cf9830bd0b5f61192f792c/.github/workflows/public-vo2-data-audit.yml). Standard-library Python, no extra solver or paid runner required. The initial run failed on delay header parsing, after downloading and verifying the archive; the corrected run completed. The source archive is public at https://doi.org/10.5281/zenodo.11241993 (not bundled). `results/r11_vo2_public_summary.csv` transcribes the successful external outputs. Its plotted quantity is an unweighted grid-point RMS of the complex differential pseudo-dielectric response in the stated finite band, not inferred intrinsic conductivity or a fit. The external run details are in `results/r11_github_execution.md`. The private research repository was not modified and no unpublished manuscript or private parameters were uploaded publicly.

The final manuscript is 64 A4 pages. New-page render and all-page text-block edge checks completed. No overfull boxes or unresolved-reference warnings were found in the final compile; the log retains any underfull boxes. The latest PDF, source, all reproduction programs, historical logs and data are included. Verify the delivered payload with `sha256sum -c CHECKSUMS.sha256` before regenerating outputs.

## R12 — full-model density bounds, Gaussian scattering, 120-interval control and public optical thresholds (1 December 2026 KST)
The R11 archive was verified (141 payloads); prior ledger is results/R11_STATUS.md. Current authority manuscript is manuscript.pdf (72 A4 pages), manuscript.tex. New mathematical statements are in sections 43–46. No previous PDF duplicate is bundled.

Run from the extracted directory (with Python packages in requirements.txt):
```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_r12_bulk.py
python certify_r12_control.py
python replay_r12_control.py
python verify_r12_experiment.py
# OPTIONAL: regenerates a candidate and OVERWRITES archived decimal control nodes.
# Any regenerated candidate requires fresh exact certification.
# python optimize_r12_control.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The new control certificate uses the stored r12_control_candidate.csv as exact decimal inputs, independently of SLSQP termination. The public-data local fit and plotting script uses transcribed successful GitHub outputs; raw archive, exact external workflow, commits and run links are in results/r12_github_execution.md. For an unmodified archive check `sha256sum -c CHECKSUMS.sha256` before executing scripts. Generated numerical output bytes may differ across library versions. Previous programs are preserved, not all rerun. See STATUS.md for mathematical scope and residual open interfaces.

## R13 — 1 December 2026 (KST)
R12 integrity audit passed for all 165 payloads. R13 adds full-oscillator dimer bounds, connected finite-volume comparison, stationary spectral compactness under stated moment hypotheses, positive low-band filter bounds, 180-segment control and a proxy thin-film inverse of archived VO2 data. See STATUS.md for limitations. All computations were local; public measured data are retained from the earlier GitHub runs. No Deepnote or new external solver run.

Reproduce from the extracted archive:
```sh
sha256sum -c CHECKSUMS.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_r13_bulk_transport.py
python verify_r13_control_lower.py
python certify_r13_control.py
python replay_r13_control.py
python verify_r13_optics.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The archived candidate is the exact decimal input to the interval checker. Optional `python optimize_r13_control.py` followed by `python polish_r13_control.py` replaces the stored candidate; recertify after any change. Optimization termination is not a certificate. Earlier checksums and logs document provenance, not fresh execution of all older programs. Raw public data remain accessible via DOI and GitHub links in results/r12_github_execution.md. Model-dependent inversion is not a calibrated measurement of conductivity.

## R14 (2 December 2026 KST)
Source: R13 ZIP SHA-256 `0b759b91ca46f94ace4fc9f36b8b0784b390d41ecbabd9114e310dbaf6004256`; all 191 source payloads hash-verified. Previous STATUS and manifest retained. No previous PDF duplicate.

New executable checks (from archive root, Python with retained requirements):

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_r14_bulk.py
python verify_r14_transport.py
python certify_r14_optics.py
python replay_r14_control.py
python certify_r14_control.py
# Optional regeneration; this modifies the R14 candidate CSV:
python optimize_r14_control.py
python polish_r14_control.py
python replay_r14_control.py
python certify_r14_control.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
sha256sum -c CHECKSUMS.sha256 # before regeneration
```

The archived R14 control certificate is for the exact decimal nodes supplied, not for arbitrary regenerated optimizer iterates. The optimizer reached iteration limits; polishing and independent certification establish feasibility. New bulk bounds are finite-volume and not uniform at fixed U. Passive open-box measure theorem is not established for the actual pumped nonpassive state; the distributional convergence theorem is not pointwise dc. Optical inverse certificates hold locally in the specified nominal proxy model and do not include calibration or experimental uncertainty. All R14 work used local Python arithmetic; no new external solver, download, or GitHub write.

## R15 (6 December 2026 KST)
R14 source archive and all 218 payload hashes verified; previous ledger/manifest retained. The cumulative manuscript is now 89 A4 pages, R15 sections 56--59. The four original bulk/material/optimal-control interfaces remain OPEN as specified in STATUS.md; the stated new local spectral, inverse-moment, field feasibility and local optical model results are separately proved or certified. The finite-delay probe is numerical only. No new external solver run or experimental data extraction.

Reproduce from the extracted directory, with the retained Python requirements:
```sh
sha256sum -c CHECKSUMS.sha256 # before regenerating files
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_r15_spectral.py
python verify_r15_pump_probe.py
python certify_r15_optics_geometry.py
python verify_r15_optics_differences.py
python replay_r15_control.py
python certify_r15_control.py
# Optional regeneration (overwrites the stored decimal candidate; recertify):
# python optimize_r15_control.py
# python replay_r15_control.py
# python certify_r15_control.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The exact certificate is for the supplied decimal node CSV. Optimizer termination is not an optimality certificate. Joint optical stress radii are hypothetical model tolerances; larger boxes did not all pass the sufficient interval test. Historical results are preserved rather than all newly executed.

## R16 (13 December 2026, KST)
The full manuscript is now 95 A4 pages (R16 sections 60--63). All 248 R15 payload checksums were checked before amendment; the previous ledger and manifest are archived. Historical tests were preserved, not all rerun. The four original goals remain open; see STATUS.md.

Reproduce from the extracted directory:
```sh
sha256sum -c CHECKSUMS.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_r16_bulk.py
python verify_r16_control_lower.py
python replay_r16_control.py
python certify_r16_control.py
python certify_r16_cube_contact.py
python verify_r16_response.py
python certify_r16_optics.py
# Optional regeneration of control candidate (requires fresh replay/certificate):
# python optimize_r16_control.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
All eight R16 Python programs were executed locally, including the optional optimizer. SLSQP hit iteration limits; exact feasibility rather than optimizer convergence certifies the upper bound. The old R13 spectral grid and endpoint certificates were hash-checked, not rerun. The finite-cube response enclosure uses the documented normwise binary64 arithmetic assumptions. The positive weak-work bound is for a nonzero-area Gaussian electric impulse, not the original cyclic vector-potential pump. The optical stress boxes are stipulated tolerances within a selected local proxy model, not instrument uncertainty estimates. No new specialist solver or GitHub run, and no Deepnote. The original Zenodo raw archive could not be downloaded here; its DOI, previous external hash and derived public tables are preserved. The exact source of the R16 patch is included in the full cumulative manuscript; the separate r16_supplement.tex is a non-standalone section extract.
