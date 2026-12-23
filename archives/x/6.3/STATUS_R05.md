# BQED–GTSM R05 — 2026-12-03 KST

## CLOSED (specified nonrelativistic point-Coulomb model)
- R04 source ZIP manifest verified before work. Two new scalar certificates with exact continuum residuals and independently repeated frozen-input checks (same exact engine, not a separate algorithm): finite-mass singlet, degree 20 / 946 terms, [-2.903305052215,-2.903304550778] Ha; finite-mass triplet, degree 26 / 1729 terms, [-2.174930194957,-2.174930190700] Ha. Frozen inputs retain the he_r04 filename prefix because the unchanged R04 engine generated them in R05. Mass input M=7294.29954171.
- Explicit exchange-resolved vector-polynomial dipole Hamiltonian, exact matrix symmetry and 16 exact polynomial identity checks (4 Laplacian sum, 8 vector-H exchange, 4 current exchange).
- Full-continuum response transfer with scalar-source error. 35-vector trials, rational arithmetic, convex midpoint/trapezoid integration on [0,128] Ha; integral G in [39.370298241718,88.199890056503]. Floating proposals are converted to exact rationals before certificate evaluation. Individual vector coefficients are not separately frozen; replay regenerates proposals and checks them, not a second independent vector run.
- Nuclear trace-subtracted vector-force tail and explicit H^2 remainder theorem. At a=15/32, K=2048, integral tail upper 41.337366733854 (scalar comparison at same parameters: 89.883761771033). Independent finite-mass triplet Bethe logarithm enclosure [2.864350616704,7.862182679809]; width reduced by about 25.24% relative to R04. No literature helium logarithm input. Finite-mass singlet interval [2.682100730313,8.755043547612].
- Finite-mass triplet pair contact remains exactly zero; Araki–Sucher error upper 0.052117607062, about 2.10 times smaller than R04. Updated contact and graph bounds in observables_r05_results.json.

## OPEN / PARTIAL
- Precision interacting nonrelativistic Bethe logarithm, singular observable and vector-response bounds remain much wider than state-of-the-art published numerical precision. Relativistic Bethe logarithm is a distinct uncomputed quantity.
- Triplet NR energy width 4.257e-9 Ha = 28.0097144495685 MHz, about 58.696 times the historical 0.4772 MHz experiment–theory difference. A gap-scale variance about 3.6e-12 Ha^2 is required just to reach the historical discrepancy scale in this energy certificate; no complete physics error budget at that level exists here.
- Complete m alpha^6, m alpha^7 and higher hard/soft matching, relativistic/radiative recoil, nuclear polarization and structure, regulator-uniform interacting QED continuum construction and total-error certification OPEN.
- Helium anomaly NOT CLOSED; universal theory NOT CLOSED. No novelty priority, peer review, experimental confirmation, or fitted offset claimed. Literature precision benchmark Korobov PRA 100, 012517 (2019), DOI 10.1103/PhysRevA.100.012517; November 2026 accepted positronium-test proposal DOI 10.1103/hwwq-vj83 is a proposal, not an experimental resolution.

## Execution / files
- Local integer/rational arithmetic and NumPy/SciPy proposal calculations; no specialist external solver needed, no GitHub/Deepnote runs, and no repository mutations. Historical R01 external evidence preserved.
- Actual outputs: energy_r05_proposal.log, verify_r05.log (2 PASS), observables_r05.log, response_r05.log, vector_tail_r05.log, check_vector_identities_r05.log (16 checks). Runtime versions in runtime_r05.json.
- Compiled A4 PDF, 47 pages. All pages rendered and contact sheets inspected; no overfull boxes or undefined citations/references in final compile. Inherited hyperref warnings on math in PDF bookmark headings only. No independent full audit of all earlier model-level proofs performed; previous derivations preserved.
