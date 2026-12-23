# Data and code availability — R17

All data and scripts necessary to independently verify the claims specific to R17 are in this cumulative archive. The primary script is `code/verify_r17_exact.py`; its immutable mathematical input consists of twelve integer numerators with denominator 10^20, the dimension-five sign mask 38 and the finite Weyl product law. The exact 12×12 Hessian entries, exact cubic coefficients, rational upper and lower deficits, and check statuses are in `certificates/r17_exact.json`.

`logs/R17_COMPONENT_VERIFICATION.txt` contains the full cumulative regression output. The earlier R1–R16 executable certificates, including independent exact Gram tests, are retained. Exact pass/fail is based on rational and algebraic operations, not numeric root-solving tolerances. This release does not contain a uniform all-d SIC-existence certificate.

## R18 addition

`code/verify_r18_exact_d6.py` contains the published Grassl polynomial fiducial, exact quotient relations, corrected normalization and direct projector/orbit checks. `code/verify_r18_cyclic_blocks.py` independently tests the cyclic Fourier and Gram identities over cyclotomic quotients in d=2,...,12. JSON certificates and executed output are in `certificates/r18_*` and `logs/R18_*`. The analytic all-d identities are proved in Main R18; no universal existence claim is made.

## R19 addition

The new files `certificates/r19_d6_local_exact.json`, `certificates/r19_structure_exact.json`, and `certificates/r19_refined_candidates.json` contain all modular points/ranks, integer structural regressions and fixed near-SIC Gaussian-integer coordinates and exact fractions. `certificates/r19_projection_diagnostics.json` contains numerical diagnostics with independently evaluated rational residuals. `code/run_verification_r19.sh` replays the exact certificates without numerical refinement. The optional search and refinement scripts are provided for reproducibility. Main R19 gives the analytic theorems and the precise universal open condition. All new numerical candidates are explicitly classified as near-SICs.

## R20 addition

`code/verify_r20_exact_d12.py` contains the Grassl (2005) Table 2 dimension-twelve algebraic coordinates, exact integer quotient-ring residual evaluation, and complete modular Jacobian rank test. `certificates/r20_d12_exact.json` records the 144 exact equalities and 16 modular ranks. `code/verify_r20_descent.py` verifies the qutrit recurrence and variance identities and runs numerical two-block descent and trajectory regressions, recorded in `certificates/r20_descent.json`. The analytic proofs are in Main R20. The critical-value computation is specified but not executed in arbitrary dimension. No experimental data are required.

## R21 addition

`code/verify_r21_exact.py` provides the independently derived dimension-seven real algebraic witness, exact 49 residual checks, and four modular rank-12 checks. It also verifies 17,423 cyclic cubic-phase Gram entries in exact cyclotomic arithmetic for dimensions 2 through 32. The JSON certificate and fresh replay logs are included. The analytic stationary-gap bound and initializer spectrum are proved in Main R21. The five historical driver replays were executed in a separate copy; original certificate bytes were retained. No universal zero-distance witness is claimed.

## R22 addition

`code/verify_r22_d8.py` and `certificates/r22_d8_exact.json` contain the exact recertification of four published cyclic orbit-8b fiducials and the phase-zero modular rank checks. `code/verify_r22_crt.py` and `certificates/r22_crt_exact.json` contain exact coprime moment and constructive upper-bound checks. The new analytic conditional interface is in Main R22; no universal embedding or zero-residual witness is claimed. All generated records are included; no experimental data required.

## R23 addition

`code/verify_r23.py`, `certificates/r23_exact.json`, and `logs/R23_EXACT_REPLAY.txt` contain exact finite regression tests of the prime cubic-phase stationary-point identities, small-prime Hessian classification, direct normalized gradient descent, and canonical skew-part formulas. The new proofs are in Main R23; implementation details are in Supplementary R23. No experimental measurements, new exact SIC dimension, or universal physical-place certificate are asserted.

## R24 addition

`code/verify_r24.py`, `certificates/r24_exact.json`, and `logs/R24_EXACT_REPLAY.txt` provide exact cyclotomic CRT sector checks, a reciprocal-unit sign example, the algebraic d=14 trial with rational root brackets, and polynomial checks for the inherited d=8 field. Selected previous exact scripts were replayed separately; see `logs/R24_SELECTED_HISTORICAL_REPLAY.txt`. All new analytical arguments are in Main R24. No experimental data or external solver outputs are claimed.

R25: `code/verify_r25.py`, `code/run_verification_r25.sh`, `certificates/r25_exact.json`, `logs/R25_EXACT_REPLAY.txt` and `logs/R25_R24_INPUT_HASH_REPLAY.txt` contain the exact reproducible calculations and input integrity record. The trace-form count, square-class compression, qubit Fourier identity and commuting-plane decision are analytically proved in Main. The finite tests are not universal existence data. No external execution or experimental measurements were performed.

## R26

The new analytic arguments are in Main R26. The finite regression code and its exact outputs are in `code/verify_r26.py`, `code/run_verification_r26.sh`, `certificates/r26_exact.json`, and `logs/R26_EXACT_REPLAY.txt`. Prior R25 hash and exact replay output are preserved in R26-prefixed log files. `logs/R26_EXTERNAL_FORMAL_EVIDENCE.txt` identifies the external pinned source and historical CI evidence; the external source and full CI artifacts are not mirrored here. No new full Lean build or all-dimensional coordinate computations are claimed.

## R27

The new analytical proofs are in Main R27. `code/verify_r27.py`, `code/run_verification_r27.sh`, `certificates/r27_exact.json`, and `logs/R27_EXACT_REPLAY.txt` contain the executed finite exact regressions. `logs/R27_R26_INPUT_HASH_REPLAY.txt` and `logs/R27_R26_EXACT_REPLAY.txt` record archive verification and prior-certificate replay. `logs/R27_EXTERNAL_SOURCE_AUDIT.txt` identifies the inspected pinned source modules. No new full Lean build, high-dimensional exact coordinate search, or experiment is claimed. The universal symmetry bridge uses the externally proved principal idempotency and unit-modulus inputs.

R28 additionally contains one publicly released decimal dimension-64 vector from Yamasaki (v1.0.0, DOI https://doi.org/10.5281/zenodo.24599010). See `data/R28_ATTRIBUTION.txt` for original path, blob identifier and license. The independently produced rational certificate does not reproduce the external exact SICX producer. All new local verification code and exact residual data are included.

R29: All new calculations are local exact rational/symbolic computations. The dimension-nine construction is based on Appleby et al., https://arxiv.org/abs/1102.1268 (v2), eqs. 25–27,60–84. See `certificates/r29_d9_exact.json` for explicit triangular quotient data and exact Fourier-orbit verification. The general bounded-discovery qubit execution is `certificates/r29_bounded_discovery_d2.json`; other regressions are `certificates/r29_exact.json`. No new measurement data. Optional direct d9 replay incomplete; log retained separately.

## R30
All new evidence is in `certificates/r30_exact.json`, `certificates/r30_sectors.json` and `logs/R30_*`. No new experimental data, no external solver outputs or private GitHub uploads. The d9 coordinate provenance remains the R29 cited Appleby et al. construction.

## R31
`certificates/r31_exact.json`, `code/verify_r31.py`, the R31 local replay and failed-attempt logs, and the input R30 manifest record the new finite certificates. No new third-party numerical or algebraic data file was imported. External 2 December preprint: https://arxiv.org/abs/2612.04533 (reported 59, 71, 83, 89 certificates not independently obtained/replayed). The R29 Bell blueprint remains in the cumulative source and PDF.

## R32
All new code, full degree-49 integer characteristic polynomial, exact sign certificate, cyclotomic multiplicity data and exact unnormalized algebraic relaxed eigenvectors and norms are in `code/verify_r32.py` and `certificates/r32_exact.json`. The input manifest, initial type-error log, final replay and literature scope are included. No new external numerical datasets, external solver artifacts or newly executed Lean logs were acquired. The R29 Bell measurement blueprint is preserved.
