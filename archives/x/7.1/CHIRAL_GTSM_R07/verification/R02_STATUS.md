# CHIRAL–GTSM R02 verification ledger — 2026-12-01 KST

## Proven results (CLOSED within explicitly defined mathematical classes)
- R01 cumulative: reciprocal elastic channel-parity envelope, Kramers-paired transmission spectrum, rectangular attainability, finite on-shell Hermitian Cayley realization, normal-lead equilibrium flux, optical positivity and throughput Pareto bounds.
- R02 Theorem 8.1: finite TR-invariant WBL junction cannot attain exact unit polarization (even varying axis) or full transmission over a nonempty open energy interval. Rationality and leading high-energy TR-invariant coefficient prove this, not a numerical grid.
- R02 Theorem 8.2: explicit uniform near-ideal construction when n>=2m, with stated coupling requirement and continuum guarantee. For B=1 and gamma=256: guaranteed transmission >=99.9755859375%, P>=99.9511599511% (formula, not measured values). Fixed-resource sharp broadband optimum is not proved.
- R02 Theorem 8.3: integrated transmission <=2*pi*min(Tr Gamma_L,Tr Gamma_R), necessary resource/bandwidth condition.
- R02 Theorem 9.1 and Proposition 9.2: sharp environment-purity envelope in a fixed-energy shell, reciprocal unitary witness, ancillary information conservation. Reset free-energy cost only for the specified cyclic memory model.
- R02 Theorem 10.1: entropy production and finite-power isothermal load bound for elastic unitary multi-terminal scattering with bounded active energy band, positive common temperature and specified chemical load. Not a sharp global efficiency formula or an inelastic-device result.
- R02 Theorem 11.1 and Proposition 11.2: Schur complement projection and small-SOC perturbation bound; Gaussian perturbation and absolutely summable T3 Fourier truncation error.
- R02 Proposition 12.1: exact finite Fock Gibbs spin null and canonical spectral sum rule; Gibbs-preserving collision construction.
- R02 Section 13: passive single-resonance helicity-selective model, fixed-total-decay critical coupling optimum.
- R02 Section 14: finite-sample discrimination bound and indistinguishability of equal reduced instruments.

## Actual execution
- R01 original ZIP: all nine manifest hashes verified. Original code and analytic envelope figure copied unchanged.
- R01 NumPy rerun: 966 grid points, 600 randomized reciprocal matrices, 101 ladder energies (three variants), one Cayley witness. All assertions passed. Max sampled ladder |P_z|=0.05482204071185582; not the synthesized optimum.
- R02: 2,916 grid points + 720 random rectangular cases, 2,406 finite-band points, 480 ancillary cases, 500 entropy cases, 200 projection cases, two 256-state Fock diagonalizations. All coded assertions passed. See r01_local.json, r02_local.json and local_run.log for actual results; platform and versions included.
- Floating-point residuals are not interval-certified numerics. Proofs are analytic and do not depend on grid results.
- Deepnote not used or queried in R02, per instruction. Historical receipt and R01 status preserved, not represented as a completed run. GitHub not used: ordinary NumPy linear algebra suffices; no professional external solver was needed. No external commit SHA or external run log exists for R02. No paid resources or public upload.
- PDF compiled with pdfTeX twice after final formatting; A4 portrait, 22 pages, 18 references, 3 captioned figures, 5 captioned tables. All pages rendered; no unresolved cross references or overfull box warnings in final compile. Original R01 theorem content retained and extended; historical status updated to actual local results in R02 text.

## Remaining genuine obligations (NOT CLOSED)
1. Select and independently parameterize an actual chemical enantiomer and its contacts: relativistic electronic structure, nuclear configurations, vibronic couplings, correlations and uncertainty. No material or measured data supplied; synthetic examples cannot substitute.
2. Prove controlled microscopic-to-continuum reduction for singular Coulomb/relativistic operators and actual lead self-energies, rather than only bounded-block Feshbach estimates. Finite rational WBL obstruction and near-ideal construction are not universal over energy-dependent physical leads.
3. Solve and certify material-specific interacting nonequilibrium transport with phonons, bath preparation and contact relaxation. A fixed-shell unitary dilation and exact finite Fock equilibrium calculation are not this solution.
4. Realize optical resonator transfer function with a passive physical Maxwell susceptibility and material oscillator-strength/bandwidth limits; choose a physical spin/chemical load and optimize under fixed actual spectral resources, temperature, and power requirements.
5. Obtain calibrated experimental data to separate competing microscopic mechanisms; validate causal claims and full efficiency ledger.

## Decisions / scope
- R02 is cumulative: sole authority PDF and TeX; earlier PDF not duplicated in slim ZIP. Historical remote metadata retained for provenance only.
- The Cayley scale family uses arbitrary dimensionless Hamiltonian entries and couplings, two-state environmental labels, four synthetic noncoplanar sites and wide-band normal leads. No claim that these are ab initio material parameters.
- The 100% goal is distinguished from the exact one-energy theorem, uniform supremum result, finite-resource efficiency constraint and actual model sample values.
- Authorship and affiliation retained from R01. Author email, approval, institutional endorsement and conflicts declaration must be verified before journal submission. No peer-review or independent formal solver certification claimed.

**Overall: PARTIALLY CLOSED (mathematical subclasses); universal microscopic/material-level CISS and actual device efficiency NOT CLOSED.**
