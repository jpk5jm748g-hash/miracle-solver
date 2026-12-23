# TOPO-QPIC R5 — 2 December 2026 KST
Global semiconductor-device objective: **NOT CLOSED**.
R4 baseline archive checked: 33/33 SHA-256 entries matched. All R1–R4 proof sections and historical solver records retained. R5 adds five theorems and two corollaries, with proofs, in the integrated main manuscript.

## Exact R5 mathematical results
- Relative-form gap theorem for all spectra (including essential spectrum); nonperiodic cellwise radius ±1% and pointwise relative permittivity ±5% in the infinite invariant continuum TM model, common gap [0.328,0.332]. The R4 reference is reciprocal and scalar; no spatial Chern claim.
- Positive-energy causal gyroelectric oscillator realizes any Hermitian transverse permittivity > I at the design frequency. Explicit slab transmission t0=-n·sigma, r0=0, Chern +1 of the control-torus eigenline. Not a spatial Bloch Chern band or a laterally confined device. This uses a constructed ideal effective medium, not a measured semiconductor.
- Uniform open stratified transfer perturbation and broadband certificate, with Chern stability for continuous controls; passive channel fidelity derived separately. At tensor norm error 0.001: lossless power >99.9977%, passive power >99.05%, ten-photon reference-inclusive fidelity >90.7%. No claimed equality/saturation of these perturbation bounds. At fractional half-bandwidth 1e-4, matrix error <0.0086 for nominal oscillator family.
- Finite symmetric architecture: exact joint area, wall-power, bandwidth, coupling and logical-erasure constrained goodput optimum. 40 layouts, 12 feasible and 28 infeasible, unique winning integer tuple (N,M,ell)=(1,1,1), B bracket and goodput strictly between 0.89412949 and 0.89412950 in normalized units. Selected illustrative rational budgets, independent flagged errors and fixed attempt rate; not measured foundry data or universal gate threshold.

## Verification
- `verify_R5.py`: exact Fraction arithmetic for scalar bounds and 40 layouts; separate floating-point SciPy Maxwell transfer checks at 121 control settings (maximum residuals about 5.42e-15). All passed. Numerical checks are not the proof of Chern degree.
- GitHub Arb 192-bit run 46761663259, job 143051565753: PASS, 200/200 band intervals, standard circular slab T_->0.89, T_+>0.96, contrast>0.055. Independent interval certificate of textbook transfer formula, not of the R5 private synthetic construction or full 3D FDTD.
- Meep runs 46760176644, 46760470349, 46761268401: FAIL, respectively package unavailable, unsupported 1D second polarization, then unphysical negative normalized flux. Root cause of third failure undiagnosed; no FDTD validation credited. All workflow versions verified against fetched Git blob SHA-1 and selected actual logs archived. Public standard-runner tests only; no private manuscript uploaded, no paid runner selected; no new Deepnote run.

## Remaining
1. Specific physically attainable semiconductor gyrotropic/nonlocal/nonlinear tensor, loss, bias energy, actual foundry envelope; connection to atomistic response.
2. Genuine spatial nonzero Chern full-vector band/physical interface, finite laterally confined 3D chip, radiation/ports and gate/decoder realization; independent FDTD discrepancy resolution. Exact slab and infinite TM proofs do not establish those requirements.
3. Real system budgets and noise model including unheralded and correlated gate faults; global optimization over actual feasible chip layouts. No universal 100% robustness, literature priority or experimental claim.
