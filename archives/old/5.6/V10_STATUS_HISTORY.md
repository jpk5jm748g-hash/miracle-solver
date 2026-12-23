# V10 — cumulative local-proof ledger

Date: 2026-11-27 (KST)
Author: Han Jae Jun, Chungnam National University
Scope: theory and synthetic checks only, no measurements. One cumulative English paper.

## Provenance
All 77 entries of the V9 SHA-256 manifest were verified against the original extracted archive. Historical local claims 1–51, sources, results, figures and scripts are retained; the old V9 ledger is `V9_STATUS_HISTORY.md`. Only the main source/PDF and packaging documents are revised, and the V10 source, verifier, result and figure are added. The previous 51 statements are not certified anew by a full line-by-line proof audit or a fresh rerun of all inherited simulations. The V10 script was executed locally with exact rational/symbolic tests and floating matrix exponentials. No external solver (including Deepnote) was needed or invoked.

## New local statements (52–58; Section 24)

| ID | Result | Scope and status |
|---|---|---|
| 52 | Separated field/reservoir nonlinear remainder and radius | CLOSED in V3/V7 model with inherited V9 semigroup certificate. K=34; r=1/39200. Sharp basin OPEN. |
| 53 | Hypoelliptic regular sector and exact stationary crossing flux | CLOSED for specified finite connected scalar ring, independent nondegenerate OU and nonreal edge products, invariant law with energy bound. Local regular crossing density/integral only; exact global rate, singular crossings and uniqueness OPEN. |
| 54 | Normalized log-mass stationary identity | CLOSED for continuum V9 invariant laws with finite H1 moments. Excludes nonvacuum law at/below homogeneous threshold and bounds off-carrier mass. Existence above threshold for general raw spatial noise OPEN. |
| 55 | Joint Gaussian contact and momentum-cutoff interacting open Fock continuum | CLOSED for fixed finite ring, prescribed summable diagonal linear pump, quadratic filter loss, repulsive contact form, trace-norm convergence for each finite time. Analytic proof, no quantitative trace-distance convergence rate or microscopic bath derivation. |
| 56 | Subthreshold interacting stationary quantum density | CLOSED for p_max<gamma and positive finite pump sum. Nonvacuum, finite number and kinetic moments. Not macroscopic condensation. |
| 57 | Depleted quantum reservoir counter coupled to interacting continuum | CLOSED for global single counter, constant bounded injection shift and summable conversion coefficients. Conservative joint contact/cutoff limit, stationary nonzero polariton occupation at every finite positive pump, exact count/kinetic balance. No material-specific or local reservoir limit or macroscopic coherence claim. |
| 58 | Full linearized reservoir finite-mode stochastic diffusive scaling | CLOSED with explicit finite set of long waves, odd ring enlargement, phase-directed scaled noise and prepared phase initial data. O(epsilon) root-mean-square error in slow-time marginals. Nonlinear KPZ reduction/exponent OPEN. |

## Verification and reproducibility
- `verify_v10.py`: executed successfully; exact K bound 1668936157/49750000 < 34; certified radius 1/39200, V9 improvement 28/17. Uses V9 inherited exact Lyapunov constants, not a new rational matrix search.
- Edge determinant r_j r_k Im(c_jk c_kj) and reservoir coefficient -2 R n_j r_j checked symbolically; selected 16-site cosine nonzero analytically.
- Exact 20-dimensional three-field-mode capped Fock number and no-jump identities; exact 35-dimensional field plus counter conversion and separate/total number balance. Hard-cap modification of pump at upper boundary explicitly included. These are finite algebra checks, not full continuum simulations.
- Exact small-k phase eigenvalue coefficients -iv and -41/20. Full three-component deterministic matrix propagators (161 saved slow times, 0–8) compared with phase diffusion on odd enlargement factors 5,9,17,33,65. Max sampled error 0.042163634370293974 at 5 and 0.003193414149551345 at 65. No measured or sampled nonlinear KPZ data.
- `results/v10_verification.json` holds exact/synthetic results. One new vector figure. Analytical proofs of flux, continuum moment identity, quantum trace-class construction, and invariant-law compactness are not replaced by numerical claims.
- Final PDF compiled twice after formatting corrections: 79 A4 portrait pages, all page text bounding boxes within page; title and new section pages 66–74 rendered and visually inspected. No overfull or undefined-reference warnings; inherited amsmath foreign-command warning remains. Earlier source and image bytes retained. PDF is searchable.

## Four remaining theoretical interfaces (excluding all empirical validation)
1. General raw spatial-noise continuum nonvacuum invariant law and uniqueness; actual global nonlinear stationary phase-slip intensity and quasistationary killed law, including density computation and control of singular/multiple crossings. V10 supplies exact regular flux and a necessary continuum balance, not the missing existence or rate.
2. Sharp deterministic no-slip basin: exact lower/upper equality. 1/39200 <= r_ns <= 1 in the same normalized chart.
3. A physical semiconductor exciton–photon–phonon/reservoir derivation with transverse bands and spatially local saturation at fixed density; quantitative cutoff error and macroscopic condensate properties. Two explicit interacting open continuum models are constructed, but their prescribed reservoirs are not derived from the material Hamiltonian. Material bath inputs are not specified; no experiment is implied as a substitute for mathematical proof.
4. Full nonlinear stochastic long-time/large-ring phase reduction, phase defects, and dynamic critical exponents of the original reservoir-coupled complex field. The finite-mode linear scaling theorem does not prove nonlinear universality.

Overall: 58 cumulative local-model entries (51 inherited historical entries and seven V10 results within their stated domains). The unrestricted research goal remains OPEN, not 100% solved.
