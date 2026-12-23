# Bose Polaron EXACT V18 — 2026-12-13 KST

## New closed results within stated hypotheses
- Uniform exponential moments of a smooth weighted local occupation for ground states of the fixed-range locally repulsive bath and signed Gaussian impurity, from V17's form bound and the ground-state transform. Does not prove long-range ODLRO.
- Uniform raw fourth RF moment at signed coupling for a decoupled interacting ground preparation. Includes weighted bath kinetic gradient control, spectral-window mass bounds, moments below order four, first three Ramsey derivatives along weak subsequences, high-frequency and short-time errors. Does not prove uniqueness of the weak limit.
- Exact tagged momentum-kick structure-factor estimator for regularized dressed curvature; explicit volume-independent finite-q error at fixed eta>0; high-frequency current-moment bound and exact remaining infrared error. Does not remove the regulator uniformly.
- Executed full-continuum 3-particle interacting isotropic Gaussian benchmark (m=M=1, L=2pi, sigma=3, mean pair amplitudes b=1 and gamma=4). Certified M* in [1.0146243,1.0150500], with all Fourier-tail, ground-vector, odd-sector resolvent and integer rounding errors accounted for. Four regularized curvature intervals. The 12 kick-Stieltjes comparisons are floating Galerkin tests only, not independent continuum intervals.
- Trimer: 3420 nonzero Gaussian terms, 5,849,910 exact integer pair integrals. Variational upper bound E3 < -0.000178137449385; lower bound -0.050 retained. No ground-level identification or spectral count from the previous residual interval.
- Analytic coupling uniqueness reduction and Cauchy Taylor error for fixed-time Feynman-Kac transforms, and uniform survival estimate for a specified loss model initialized in the interacting ground state. No inference of an actual multichannel rate.

## Verification and reproduction
- Checked every entry of the 312-entry V17 manifest before editing. Prior code, numerical results, raw public processed measurements and functional blueprint retained; superseded main PDF/TeX replaced by cumulative version, not nested prior archives.
- Executed `v18_trimer_proposal.py`, `v18_trimer_verify.py`, `v18_continuum_mass.py`; exact endpoints checked with Fraction. Two failed guarded attempts at the mass verifier recorded separately (integer norm limit and large-integer output limit). Final accepted code uses guarded integer operations, arbitrary-precision accumulation and outward rational bounds. Numerical benchmark widths, amplitudes, finite trial choices, momentum and regulator settings selected by assistant, not experimental values.
- No specialized external solver needed for these computations. No new GitHub execution, Deepnote, or cloud storage action. Previous GitHub provenance retained. No assertion that all old proofs or computations were independently rechecked.
- 2026 official article/source rechecked; CAM.134561 and DataCite inaccessible again. No new fit to actual same-Hamiltonian experiments, no apparatus construction.

## Remaining original target — NOT CLOSED
1. Unique thermodynamic zero-temperature insertion energy in general fixed-range interacting bath; analytic reduction and stability are insufficient.
2. Uniform infrared control and unique physical dressed branch, hence unregularized thermodynamic effective mass.
3. Generic finite-coupling mobile interacting quasiparticle pole/resonance and physical lifetime; no unit-weight atom does not prove absence of all atoms.
4. Bulk interacting low-temperature condensation and zero-temperature impurity transfer; local moment bounds are not ODLRO.
5. Precise trimer ground energy and physical multichannel recombination. New upper bound improves only the variational side.
6. Unique dense interacting real-time limit; regularity established along subsequences, not their coincidence.
7. 2026 data and calibrated microscopic experimental fit; actual apparatus implementation unperformed.

- Cumulative manuscript: 123 A4 pages. New pages and first page rendered and visually inspected; all page text blocks checked for page overflow. Final compile has no overfull hbox warnings.
