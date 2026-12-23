# V6 — Cumulative Exact-Local-Proof Ledger

**Date:** 2026-11-24 (KST)  
**Author:** Han Jae Jun, Chungnam National University

## Scope and cumulative history

V1–V5 (25 local statements) retained, with their original restrictions. Original V5 archive SHA-256 manifest verified before editing; prior statuses retained as history. Six prior verification scripts rerun successfully; this is a reproducibility check, not independent re-proving of every inherited result. V6 adds six theorems (ledger 26–31) in `V6_ROBUST_MICRO_EXTENSION.tex`. Each theorem is proved in its explicitly specified model. No general physical equivalence or measured sample performance is asserted.

## New statements

| Ledger | Local theorem | Status and scope |
|---|---|---|
| 26 | Spatially forced nonlinear continuum | CLOSED: explicit sufficient invariant-ball inequality in the V3 stable filtered spinor/reservoir PDE. Full Sobolev constants defined; no sharp or numerical global basin radius claimed. |
| 27 | Spatial T³ invariant graph | CLOSED: continuous phase-quotient graph and local attraction by contraction, for small continuous pump/detuning; no arithmetic frequency condition. Not absolute optical phase locking. |
| 28 | Gaussian spatial winding survival | CLOSED: finite-horizon lower probability and lower mean residence-time bound for finite-rank stationary OU detuning; deterministic budget and physical nonnegative pump required. Not exact phase-slip first-passage distribution. |
| 29 | Homogeneous quantum density limit | CLOSED: finite-cutoff, constant-rate reservoir pump Lindblad counting model with exact stimulated plus spontaneous scattering; quantitative uniform-in-time-on-compact-intervals convergence in probability at large occupation. Number-diagonal model does not establish a nonzero complex order parameter. |
| 30 | Lower-polariton projection certificate | CLOSED: trace-norm residual/Duhamel bound in finite-dimensional Lindblad model; explicit Hopfield interaction and unequal-loss leakage. Strong coupling alone is not claimed to make the bound small. |
| 31 | Density-only impulse tomography | CLOSED: algebraic inversion using four derivatives from two spatial Fourier modes, deterministic finite-difference error with parameter interval propagation. Calibrated linear pump impulse and known reference coefficients required. |

## Executed checks

- Prior scripts `verify_exact.py`, `verify_extension.py`, `verify_continuum_v3.py`, `verify_gaussian_v4.py`, `verify_t3_dephasing_v4.py`, `verify_colored_t3_v5.py`: all PASS in this release.
- V6 `verify_robust_micro_v6.py`: PASS. Exact symbolic derivative identities checked with SymPy, all 120 floating-point finite-difference tests pass.
- Spatial nonlinear collocation: 32/48 points, same stationary OU samples interpolated linearly at 1,201 knots, T=24; minimum sampled density 1.3730996509822853 on 48-point grid, no sampled winding deviation, maximum absolute RMS difference 9.87361e-7. Sampled minimum-density differences are not a continuum error certificate.
- Counting limit: 160 trajectories per scale, endpoint Euclidean RMSE 0.33653846, 0.15306871, 0.08522491 for K=40,160,640; exact finite-state jump rates simulated.
- Two-band Lindblad: N=3, interacting unequal-loss E_LP=0.2227980146; max sampled trace error 0.1202357768, no bound violation; invariant equal-loss noninteracting case max error 4.18e-16. The small negative computed density-matrix eigenvalue -1.57e-16 is numerical roundoff, not a physical negative probability.
- Exact synthetic tomography: max absolute parameter error 3.7747583e-15; best sampled noisy finite-difference parameter error 0.0076621, distinct from exact-moment inversion. No measured detector accuracy implied.
- Survival ratio illustration b/sigma*=16, m=2, a*=1, T=100 gives bound p_T=4.39193261242586e-11; not an evaluated sample's noise budget.

## Exact outstanding interfaces (not closed)

1. Full spatial quantum-to-complex-field limit: V6 theorem 29 controls number-diagonal homogeneous densities, not quantum phase coherences and spatial interacting-field convergence. Actual bath scattering, saturation and non-Markovian reservoir kernels must be specified.
2. Nonlinear stochastic long-time distribution: theorem 28 is a local finite-horizon estimate. A sharp first-passage/phase-slip rate, globally attracting stochastic invariant law or unrestricted-noise winding stability is not deduced. Thermodynamic-limit critical behavior is not proved.
3. Material and geometry handoff: actual transverse-mode separation and loss/filter implementation, twist seam transporter, sample-specific Hopfield and interaction coefficients, pump conversion, spatial noise and detector response require measurement or specified microscopic input. No fabricated physical calibration.
4. Numerical nonlinear basin size and sharp disturbance boundary: theorem 26 gives an explicit inequality with finite constants determined by norm bounds. The supplied sample does not certify the full basin numerically, nor optimize it.

**Overall:** 31 cumulative local-model statements, six new in V6 CLOSED. Original universal or experimental device target is not declared CLOSED. No claim of 100% energy efficiency or an exact unrestricted phase-slip lifetime.
