# EP R4 — cumulative authority status
Date: 2026-12-02 KST. Author designation retained: Han Jae Jun, Chungnam National University. **Overall NOT CLOSED.** R3 input archive all 42 SHA-256 entries passed. Historical status, evidence, data and code retained. One cumulative authority PDF.

## Exact R4 results (specified model classes)
- Passive causal uniform Drude Maxwell continuum in the R2 PEC azimuthal sector: positive field/current energy, dissipative current, exact complete EP2 curve and unique EP3 per positive spatial mode. Exact order-three Jordan chain at collision rate 3 sqrt(3) omega and plasma angular rate 2 sqrt(2) omega. This is an overdamped/critical transient, not the original high-Q dielectric two-ring EP.
- Sectoral continuum proof: all infinitely many higher spatial modes excluded in |s+1| <= 1/2 at the normalized EP3; contour resolvent norm <=171. Rank-three isolation in the specified sector, not a full-space multiplicity assertion.
- Explicit real two-control retuning: square [-1e-5,1e-5]^2 in depressed-cubic coordinates, bounded real continuous perturbation <=1e-12 in normalized energy-space operator norm. Riesz moment errors and degree ensure a triple root, nonzero centered square proves EP3. No claim that arbitrary geometry/PML changes are bounded this way or that actual hardware satisfies this conservative bound. Physical application also requires passivity.
- Exact observable electric response exp(-t)(1+t-t^2) and third-order transfer pole; exact minimal Hankel recurrence and determinant. Real two-control cubic has no nontrivial permutation along nondegenerate closed loops. R1 complex EP2 monodromy remains separate.
- Hard-cap rest-to-rest first-order-lag actuator: exact time minimum, bang-bang attainment, unique clipped exponential quadratic-energy minimizer with simultaneous peak command and energy constraints. Sharp fixed-time unconditional fidelity, Gaussian additive command-noise average, within commuting uniform-loss open-loop model. Actual slew limits, noncommuting drives, feedback, electrical calibration not asserted.
- Exact single-excitation rate-encoding QFI and survival-only comparator; exact flagged success/failure QFI identity. Not general optimization of arbitrary parameter-dependent dissipators.

## Local independent computations
`r4_verify.py` executed; exact SymPy identities and Fraction inequality assertions PASS. Floating expm discrepancy 4.192745897426761e-15; Hankel recurrence discrepancy 1.0835776720341528e-13; naive eigensolver EP3 split 4.161428467264194e-6 (spurious rounding sensitivity). Six cap-energy examples checked; maximum moment residual <4e-14. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. Floating diagnostics are not interval proofs. Exact proof bounds are independently rational-checked.

## Actual professional external solver: GitHub Actions
Public generic dimensionless 3D ring benchmark, not the R1 device or the novel Drude proof. Standard hosted ubuntu-24.04 runner, no paid runner requested, no Deepnote. PR 158, unmerged; commit 88214047da9317d6539140a125e83d2665ed0d5b; workflow blob 43ac3421aa3828ff88730fcd83914e5828436279. Run 46791452085, job 143154668013, SUCCESS. Python 3.12.16, PyMeep 1.35.1, NumPy 2.5.5, SciPy 1.18.1. Simulation elapsed 223.7521 s. Resolution 14,18,22; each 301 source-free samples at four monitors, first 225 used for fit and 76 held out. All tested fitted poles pass the stable-modulus filter. Rank-16 held-out relative errors 3.5078%, 5.5060%, 3.8413%, respectively. Independent local refit from downloaded actual raw traces matches nine reported fits with maximum discrepancy 8.426592756904938e-14. Mesh pole drift remains; no EP or continuum certification. Artifact 15561352801 downloaded, six-member ZIP integrity verified and retained in `r4_github_raw.zip`; 14-day GitHub retention does not affect this local copy. Included workflow matches fetched Git blob SHA. Public workflow contains only generic benchmark, no unpublished paper/proofs or private data.
- https://github.com/jpk5jm748g-hash/miracle-solver/pull/158
- https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46791452085

## Remaining open obligations
1. Actual optical dielectric dual-ring geometry with measured constitutive dispersion, ports, radiation, sidewall scattering, tuning, mesh/PML resolvent validation and isolated defective doublet. New shared-pole diagnostic is predictive on a finite held-out interval, not an EP root enclosure; nearest pole matching is not one-to-one. The Drude PEC continuum is a separate constructive model.
2. Real material satisfying Drude EP3 values and PEC geometry, full-space spectral isolation, calibrated loss and excitation/readout. No actual material or hardware identified or fabricated.
3. Joint noncommuting ring control with finite slew, real actuator and wall-plug power, nonlinear gain, full-spectrum many-photon active optimum and measured quantum/thermal noise. Universal unconditional 100% does not follow from the restricted sharp results.
4. Independent physical experiments, fabrication, peer review and any formal proof-assistant verification. No priority claim.

## Reproduce
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python r4_verify.py
OPENBLAS_NUM_THREADS=1 python r4_ringdown_audit.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
Previous scripts and results retained. `r4_github_workflow.yml` is the actual remote workflow; the downloaded ZIP is the original external artifact, not synthetic traces. `r4_ringdown_audit.py` is signal processing, not a second FDTD simulation. Checksums certify bytes, not validity; recomputing figures or the PDF can change bytes. No public upload of this cumulative manuscript.
