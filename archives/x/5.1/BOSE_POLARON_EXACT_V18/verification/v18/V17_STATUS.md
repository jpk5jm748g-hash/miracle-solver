# Bose Polaron EXACT V17 — 2026-12-12 KST

## New results established within stated hypotheses
- Fixed-range locally repulsive bath: weighted local occupation-square form bound relative to the interacting bath reference energy, uniform signed impurity insertion stability (including attraction), conservative quench local second-moment bound, signed real-time coupling stability and signed local-path spectral accumulation laws. Does not prove uniqueness of the local interacting bath state.
- Uniform mobile-to-static ground-energy estimate 0 <= E_M-E_static <= K_g/sqrt(M) for large M, for either sign of fixed Gaussian coupling, independent of volume at fixed density. Does not identify a finite-mass dressed curvature or prove static energy uniqueness.
- Static repulsive finite-width Gaussian, ideal bath at zero temperature: exact drift-plus-Lévy RF representation, C-infinity bounded density, no atoms, exact square-root imaginary-time and real-time decay exponents and logarithmic threshold probability asymptotic. Does not apply to a generic mobile interacting bath.
- Exact integer interval radial Taylor verification: attractive first resonance [1.34200230, 1.34200234], repulsive scattering length brackets for lambda=1,2,4. Borromean existence for the same three-body model at u=0.001 throughout [1.34018350, 1.34200230], using inherited binding upper certificate and monotonicity/Lipschitz comparison.
- Exact rational propagation of static RF edge and asymptotic coefficients.
- Actual full-space trimer residual, 2,953,665 Gaussian pairs, outward binary long-double arithmetic: residual at center -0.0004 in [0.00033337985469,0.00033337985472]. Some discrete eigenvalue in [-0.00073338,-0.00006662]. The ground level is not identified by the residual; inherited ground-energy bracket [-0.050,-0.00017812) unchanged. An exploratory residual minimization did not improve the enclosure and is not used for proof.

## Verification and reproduction
- Verified every entry of the 286-entry V16 package manifest before editing; preserved previous codes, certificates, 2025 processed data and V15 blueprint. No claim of independently rerunning or re-proving the entire previous research.
- Executed v17_radial_certificate.py, v17_static_constants.py, and compiled v17_trimer_residual.cpp on local host, with actual output logs. Residual arithmetic trust boundary: long double 64-bit significand, nearest rounding for elementary ops, outward nextafter and validated square roots; no fast math. Radial and coefficient certifiers are integer/rational.
- 116-page English cumulative PDF compiled twice, new pages rasterized and inspected, every page text bounding box checked. Prior pages not visually re-inspected individually. Old hyperref bookmark and amsmath warnings may remain.
- No new specialized external solver necessary; no Deepnote or GitHub run in V17. Previous GitHub data acquisition provenance preserved. All new cutoff, benchmark density, residual center, and trial selection are explicit mathematical/numerical decisions, not measured data.
- 2026 CAM.134561 again inaccessible; no same-Hamiltonian experimental fit or apparatus validation performed.

## Remaining original target — NOT CLOSED
1. Unique thermodynamic ground insertion energy for general fixed-range interacting bath (including fixed finite impurity mass); heavy-mass convergence alone does not settle it.
2. Thermodynamic dressed effective mass: uniform infrared control, genuine dressed branch and uniqueness remain unresolved.
3. Generic finite-coupling mobile interacting quasiparticle pole/resonance and physical lifetime; static ideal reference law closed only.
4. General fixed-range bulk interacting low-temperature BEC (and zero-temperature impurity transfer).
5. Precise three-body ground-energy enclosure and actual multichannel recombination rates; eigenvalue existence bracket does not locate the ground uniquely.
6. Unique dense interacting real-time limit (only subsequential signed law proved).
7. 2026 data and independently calibrated microscopic same-Hamiltonian experiments, actual apparatus implementation.

No claim of 100 percent solution or energy-conversion efficiency; the original spectral target is not closed.
