# V9 — cumulative local-proof ledger

Date: 2026-11-27 (KST)
Author: Han Jae Jun, Chungnam National University
Scope: theoretical work and synthetic calculations only. No measurements.

## Provenance and audit boundary

All 71 entries in the original V8 SHA-256 manifest were checked before editing. The V8 source, historical ledgers, scripts, figures and results are retained (V8 status copied to `V8_STATUS_HISTORY.md`). The main source is revised and includes `V9_RECURRENCE_UV_PHASE.tex`. The 44 inherited entries are historical local-model claims; V9 does not certify them anew by a full line-by-line audit. The V9 verifier was run successfully. Earlier verifier reruns are documented in their original ledgers; this edition does not claim a fresh execution of all nine inherited scripts.

## New local statements (45–51; Section 23)

| ID | Statement | Status and domain |
|---|---|---|
| 45 | Improved initial no-slip radius | CLOSED for the V3 filtered continuum and V7 chart, unforced. Exact rational metric certificates; actual optimal radius not computed. |
| 46 | Repeated completed polygonal winding transitions | CLOSED for finite connected selected-channel nearest-neighbor ring, nondegenerate independent OU detuning at every site, V8 positive-mass pump condition. Almost-sure recurrence and positive expected successful-block rate; not exact stationary crossing intensity or continuum rate. |
| 47 | Continuum stationary-law compactness | CLOSED for selected scalar filtered ring, smooth real profiles with finite-dimensional OU amplitudes and stated initial conditions. Occupation measures tight in H^s (1/2<s<1); invariant subsequential limits. Nonvacuum persistence remains OPEN. |
| 48 | Gaussian contact-interaction limit | CLOSED for fixed N, repulsive closed Hamiltonian, fixed ring and carrier. Norm-resolvent error O(epsilon^1/2); does not include reservoirs. |
| 49 | Free open quantum continuum and UV obstruction | CLOSED for independent free boson modes with flat subthreshold gain and quadratic filter loss. Trace-distance tail O(1/M), finite mean total number, divergent kinetic energy. Not interacting above-threshold condensation. |
| 50 | Deterministic nonlinear modulation residual | CLOSED for sufficiently smooth periodic slow phase and explicit ansatz. Field residual O(epsilon^4), reservoir O(epsilon^3). Not long-time approximation or stochastic scaling convergence. |
| 51 | Nonlinear Burgers slope equilibrium and spatial coherence | CLOSED for stated unwrapped mean-zero slope Galerkin model and stationary Gaussian limit (standard invariant-law result with finite-ring coherence). No claim of new general KPZ universality or physical polariton temporal scaling. |

## Verification

- `verify_v9.py` executed successfully: 14 realified rational Lyapunov matrix certificates, exact pi enclosure, high-mode inequalities, stable zero block, and nonlinear radius arithmetic. Candidate matrices are proposed numerically, checked with exact rational determinants. C=14, alpha=17/100, K=56; radius 17/1097600 = 1.5488338192419823e-5, improvement 190.3206997084548 over V8. Actual radius remains bracketed by this lower bound and 1.
- Exact symbolic cancellation of the slow-modulation field and reservoir coefficients; nu=41/20, lambda_tilt=-11/50. Exact symbolic energy and divergence checks for cutoff four; general Fourier proof in article.
- Finite-ring stationary coherence numerical max error at 512 positive modes: 0.00015626417133784987, compared with exact infinite-cutoff expression; analytic tail bound holds at each tested cutoff.
- Free open quantum ring: cutoff 512 mean number 9.186994405704484, kinetic energy 1011.2195083914428 in specified dimensionless units. Analytic tail proof separate from floating-point checks.
- Synthetic deterministic 16-site control, starting at a single populated vertex: final relative winding sequence 0,1,0,1. Smallest endpoint vertex modulus about 2.68814e-5. This is not an OU Monte Carlo measurement or numerical certificate of the recurrence probability.
- The continuum stationary-law result and contact norm-resolvent result are analytical; no numerical continuum invariant-law sampling or interacting quantum time propagation is claimed.
- PDF compiled twice: 69 A4 portrait pages, 28 figures, no overfull or undefined reference warnings; an inherited amsmath foreign-command warning remains. Rendered title and revised pages 57–69, inspected contact sheet, all pages checked for text bounding boxes and A4 sizes.

## Exact remaining theoretical interfaces (measurements excluded)

1. Actual nonlinear stationary phase-slip intensity and killed-process eigenvalue/quasistationary law, numerical values of recurrent-control probability bounds, nonzero continuum invariant measure and uniqueness. V9 excludes general eternal no-slip on the specified finite ring; it proves compactness, not nonzero continuum persistence.
2. Equality of the sharp no-slip basin bounds. V9 improves only the certified lower endpoint, same norm and V3 chart.
3. Interacting open fixed-density quantum continuum with simultaneous control of singular contact interaction and unbounded bath operators, and a material-specific exciton–photon–phonon/reservoir and transverse-band derivation. The two independent quantum results cannot be combined without a new proof. Bath Hamiltonian/spectral input is missing, not a measurement requirement.
4. Full nonlinear stochastic phase-reduction over large times and thermodynamic limits, including phase-defect control and the dynamic critical exponents of the original complex polariton field. A deterministic residual or the standard invariant slope measure is not this theorem.

Overall: 51 cumulative local-model entries (44 inherited historical entries and 7 new statements proved within the above domains). The unrestricted theoretical goal remains OPEN. No physical or empirical performance claim, and no universal 100% closure claim.
