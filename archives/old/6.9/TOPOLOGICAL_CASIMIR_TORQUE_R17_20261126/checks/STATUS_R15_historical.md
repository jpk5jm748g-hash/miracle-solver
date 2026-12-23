# R15 — local proof and numerical closure ledger

Date: **2026-11-25 KST**. Authority: the single cumulative R15 TeX and matching 76-page A4 PDF. R14 input ZIP hash was independently verified as `fb9816aad882855c1649fa9a0d89af11c3107b70fa30aa69cc8db0057461c077`. The R14 proof scope and ledger are retained in `STATUS_R14_historical.md`.

## 1. Full finite-period signed difference — CLOSED in the declared model

- Hypotheses: original finite-thickness Möbius optical ribbon, spherical uniaxial probe, d=2 um, T=300 K, local passive causal Lorentz dispersion, mean-zero cubic static scalar-potential convention, positive-frequency vector Maxwell modes. All assertions use the relative two-body determinant.
- Exact mixed derivative: `Delta tau_n = -k_B T w_n integral_0^1 tr(M'_t delta P) dt`. Derivation uses finite-rank relative determinants and Hilbert-Schmidt convergence, not isolated continuum self-determinants. The difference of B resolvent rows carries an explicit x factor; hence bounds are uniform in independent positive x,y.
- R14 coefficient and image Hessian lemmas retained. Replay of both exact rational programs: PASS. `r15_finite_cell_allorders.py` verifies the nonasymptotic total error (static L^-5 kernel remainder, nonlinear path correction, every positive Matsubara image). For eps=0.020, L>=900 um, error/leading lower bound <0.626652 and <2/3. For eps=0.033, L>=4000 um, ratio <0.571447 and <4/5. All thresholds use exact fractions and monotone normalized errors. Positive-handed torque difference is negative; reflection reverses it.
- At eps<=0.020, L>=900 um, `abs(Delta tau) < 6.5e-6 tau_ref`; a strictly positive magnitude lower bound is `k_B T chi_A chi_B V_A V_B /(7200 um^3 L^3)`. These are sufficient periods, not optimal thresholds.
- This branch inherits the R14 analytic coefficient/lattice proofs. This pass replayed their rational certificates; it is not a new exhaustive proof audit of every historical R1–R14 lemma.

## 2. Independent continuum torque and spectral enclosures — CLOSED at the executed coarse tolerance

- Actual 3D material volumes represented by exact rational parameter cells and the exact ribbon Jacobian. Cross kernels enclosed on every point of each pair cell using directed binary64 arithmetic with rational Taylor trigonometric/exponential bounds. This is not a centreline reduction. Assumes standard IEEE-754 correctly rounded basic arithmetic; no fast-math.
- Three independent physical meshes: 256x8, 2048x64, 6144x96. Original equal contrasts 0.020, d=2 um, T=300 K, theta=0, m=+1, isolated space. Modes 0..10 explicitly evaluated; all remaining modes bounded by exact rational Yukawa tail.
- Direct continuum interval at finest mesh (outward reported): `3.149 < tau/tau_ref < 8.679`; complete thermal tail <0.000118176 reference units. Direct all-orders deviation from the interval Born contribution is <0.689144 reference units. This independent sign certificate does not use the R6 centerline certificate.
- Separate actual-domain finite-rank response trial: sampled 27 Fourier cubes in each body's volume space, an explicitly declared spectral midpoint for unresolved self response, full inverse actions with Neumann remainder, full round-trip inverse with tail. The computed matrix torque for n=0..10 lies within `[5.60232197,5.60232200] tau_ref`. Its global continuum-to-trial enclosure including all self uncertainty, cross mesh, arithmetic error and thermal tail is `[2.4912,8.7135] tau_ref`; thus it independently certifies positivity. The half-identity is a numerical trial, not a modification of the physical model.
- All compact round-trip ordered eigenvalues for executed modes are enclosed by verified eigenbasis residuals and Weyl bounds; all eigenvalues omitted by the trial rank have a certified ceiling. For all omitted frequencies the uniform round-trip envelope and frequency-tail bounds apply. Full dimensionless single-body optical volume T spectra are enclosed by finite Gram spectra plus complement scalar and operator-norm error. JSON contains each mode's detailed intervals. This is not an exterior partial-wave decomposition.
- The manuscript provides a constructive residual/refinement convergence principle on exact domains. Arbitrarily high precision refinement of the singular self operators has not been executed; the current finite-band self approximation is deliberately bounded rather than treated as exact. A high-precision exterior T-matrix solve for all modes and angles, or a prescribed smaller tolerance, is NOT CLOSED if required as a separate deliverable.

## 3. Physical/experimental scope — outside this requested pre-experiment pass

Measured causal dielectric data, manufacturing, calibrated torque detection, thermal/mechanical noise, and experiment remain unverified. The statements are about the specified admissible Maxwell–Lifshitz model, not a fabricated or measured device. No 100% measured efficiency is claimed.

## Artifact audit

- R14 source ZIP hash matched and its two exact rational certificates replayed successfully.
- R15 exact finite-cell certificate: PASS; independent continuum calculation including all three meshes: PASS. Execution logs and JSON files included.
- English PDF: 76 A4 portrait pages, all rendered, text blocks within page boundaries, final LaTeX compilation with no overfull boxes or unresolved cross references. Source and PDF correspond.
- `SHA256SUMS.txt` covers every file other than itself. ZIP CRC and manifest re-read are verified after packaging.
