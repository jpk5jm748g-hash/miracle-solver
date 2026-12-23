# Bose polaron V15 — verification ledger, 2026-12-07 KST

## Newly proved in their stated scopes
- All-density canonical thermal RF weak limit for a finite-mass mobile impurity in a repulsive ideal bath, including critical and condensed densities, closed Laplace interval, bounded momentum kick and compact-time characteristic-function convergence. Proof: canonical cycle factorial moments, long-cycle mixing gaps, periodic backward Brownian killing capacity. This is not the fixed-range interacting bath.
- Exact mobile ideal-bath thermal constant-orbital condensate density $(rho-rho_c)_+$; unconditional relative-entropy transfer of concentration of a bounded macroscopic observable, if it concentrates in the decoupled Gibbs bath. No general bulk BEC existence theorem is inferred.
- For smooth repulsive interacting baths, local stationary ground-state path-law subsequential compactness and convergence of RF Laplace transforms along these subsequences. No uniqueness or spectral-edge convergence inferred from compactness.
- Exact tagged displacement characterization of the existing inverse-frequency mass defect; no proof the defect vanishes.
- Three-body Dirichlet localization error, with R=10000 and IMS error <4.935e-8. The bounded-domain eigenvalue was not solved; the inherited actual bracket [-0.050,-0.00017812) is unchanged.
- Explicit self-adjoint channel-completion family exhibiting nonidentifiability of a physical inelastic coefficient from the elastic block alone.

## Executed V15 computations
- v15_condensed_mobile.py: 400,000 path draws, eight cases (two g, two s, mobile/static), 50,000 each. Canonical-limit sampling uses the finite-cycle and condensed backward-path Poisson functionals. Separate finite-cycle/past-time errors; 99% simultaneous Hoeffding intervals under independent ideal samples. Floating RNG/arithmetic not interval-certified. No dense interacting simulation performed in V15.
- v15_capacity_bounds.py: exact rational certificate for rho_c in [0.165866475707,0.165871948258] and all-density ideal model at rho=1/4, beta=m=M=sigma=1: F(g=4) in [0.548058719467,1], F(g=12) in [0.986569563421,3]. Applies also to static impurity; not a narrow numerical determination.
- v15_ims_check.py: exact rational IMS threshold/error check; no finite-domain eigensolver run.

## Remaining original target — NOT CLOSED
1. General fixed-range interacting zero-temperature insertion energy limit and uniqueness; dense interacting finite-temperature critical/condensed RF law.
2. Uniform infrared control, uniqueness, and positive thermodynamic dressed inverse mass, actual dressed branch and its curvature.
3. Generic microscopic spectral pole/resonance existence, intrinsic linewidth and lifetime.
4. General fixed-range bulk interacting BEC and unconditional zero-temperature transfer.
5. Narrow trimer eigenvalue enclosure; specification and computation of actual physical multichannel recombination rates.
6. Uniqueness of interacting thermodynamic real-time law and dense interacting dynamic QMC.
7. CAM.134561 2026 dataset unavailable in this turn; calibrated same-Hamiltonian fits, raw covariance and actual apparatus validation not completed.

## Provenance and reproduction
- V14 manifest (245 entries) verified before editing; all prior certificates, scripts and data preserved, with historical status and manifest saved in verification/v15. Redundant older cumulative TeX and PDF omitted from the new slim package; original V14 ZIP unchanged. Earlier numerical runs were not all repeated.
- Three V15 scripts executed locally; no specialized external solver necessary, no new GitHub run and no Deepnote use. Existing public-data access logs and Cambridge 2025 published measurement archive retained.
- V14 functional experimental blueprint retained, no hardware fabrication/measurement performed. Benchmark parameters selected for mathematical/numerical tests, not calibrated experimental fit. This is a theoretical spectral paper, not a device-efficiency optimization.
- PDF compiled twice, 104 A4 pages; no overfull box or unresolved references on final compile, all-page text boundary check passed, pages 94–104 rendered and inspected. Overall NOT CLOSED.
