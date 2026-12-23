# Bose polaron V13 verification ledger — 2026-12-02 KST

## New mathematical results within explicit scopes
- Positive fixed-temperature reduced-density-matrix comparison for a canonical continuum Bose bath with an arbitrary nonnegative normalized impurity potential: unconditional equivalence of positive macroscopic zero-mode occupation (and positive ODLRO along specified sequences) between the bath and coupled bath at every fixed finite beta. Does not prove existence of BEC in the unperturbed general bath or zero-temperature transfer.
- Uniform exponentially tilted RF second moment: endpoint tail bound and first-derivative convergence on the closed complex thermal strip along any weakly convergent subsequence. Free-energy and reverse-law limits determined by the same forward limit. Does not prove forward limit uniqueness.
- Uniform inverse-mass logarithmic modulus for ground insertion energy, joint concavity in inverse mass/coupling, Gaussian-width order of ground energy and thermal free energy. No thermodynamic branch uniqueness or uniform dressed mass claimed.
- Positive thermal impurity winding bounds: full canonical thermal twist stiffness vanishes at fixed beta in the thermodynamic limit, independently of bath interactions. The free example establishes noncommutativity of the orders of limits. This quantity is distinct from the ground-state fiber curvature.
- Phase-sensitive positive spectral-window bounds and exact finite-time pole nonidentifiability among positive laws with finite mean. No empirical proof of existence/absence of a true microscopic pole or intrinsic linewidth.
- Same Borromean trimer: exact interval lower bound -0.050; previous V11 upper bound -0.00017812 retained (not newly rerun). 7,427,883 nodes; 3,713,939 accepted boxes; 3 triangle-pruned; 506 scalar intervals; tails -0.036504505967, -0.012187186493. Worst accepted lower endpoint -0.049999999032. This narrows the interval but does not resolve binding scale or multichannel recombination.
- 38 official processed 2025 complex Ramsey curves, 266 windows with phase and amplitude, exact rational bounds including pi and cosine remainders. Analyst-selected centers -100,-50,-25,0,25,50,100 kHz, half-width 2 kHz and k=3 reported-error simultaneous scenario. Not statistical joint coverage, not direct Gaussian Hamiltonian fit, not shot-level data. Prior official dataset and provenance preserved.

## NOT CLOSED — original problem
1. Unique fixed-range interacting zero-temperature insertion-energy limit at general density, and dense thermal forward law uniqueness.
2. Uniform infrared dressed curvature, thermodynamic quasiparticle branch and unique effective mass.
3. Generic fixed-coupling microscopic poles/absence, resonance continuation and intrinsic lifetime.
4. Bulk fixed-range interacting bath BEC at general density and low temperature, and unconditional zero-temperature transfer. Thermal transfer at fixed beta now proved without differentiability.
5. Narrow trimer ground-energy bracket and actual multichannel recombination coefficients.
6. Dense fixed-range interacting thermodynamic real-time uniqueness with controlled finite-size error.
7. 2026 data retrieval, experimental shot-level covariance and calibrated same-Hamiltonian comparison. DOI and DataCite web retrieval inaccessible in V13; prior GitHub 404 retained, no new remote run claimed.

## Reproduction and audit decisions
- Verified all 202 V12 archive manifest entries prior to modifications (V12_MANIFEST_CHECK.log). V12 archive is the authority input. Earlier numerical codes and data are preserved, not exhaustively rerun or newly audited.
- Actually executed code/v13_trimer_lower.py and code/v13_complex_windows.py. Standard-library Python integer and Fraction arithmetic, no specialized external solver required. No Deepnote or new GitHub job. V11 upper certificate retained unchanged.
- The V13 manuscript includes the cumulative earlier sections, plus all new proofs. Redundant V12 PDF and duplicate full source are omitted from the new slim archive; the original V12 archive remains unchanged. V12 README, status, manifest, RUN_CHECKS and all code/data/logs retained. Earlier verification manifests describe their historical packages.
- The new results are theoretical/mathematical and deterministic envelope computations. They have not been independently peer reviewed. No efficiency functional is defined for this spectral research. Global result NOT CLOSED.
