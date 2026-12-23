# NAT R02 — cumulative authority / verification ledger
Date: 2026-11-30 KST. Reuses R01 as the initial baseline (all mathematical results and both figure source files retained in latest manuscript). R01 old PDF not bundled. R02 is the cumulative authority.

## Closure
| Task | R02 status | Evidence / unresolved physical obligation |
|---|---|---|
| 1 | PROVED | Three entropy definitions, exact finite spin shell and canonical comparison. Not a universal resolution of the entropy-convention debate. |
| 2 | PROVED | Finite-dimensional canonical existence and uniqueness; trace-class condition for general spectrum. |
| 3 | CONSTRUCTED | Exact interacting 8-spin periodic Hamiltonian and scalable independent-spin contact dynamics. |
| 4 | PROVED | Finite-level Gibbs diagnostic; inversion alone insufficient. |
| 5 | PROVED | Energy-preserving finite product-Gibbs exchange identity. |
| 6 | PROVED | Canonical entropy, capacity, signed free-energy extremum. |
| 7 | MODEL SOLVED | Finite-rate crossing, reversible-network spectral gap bound, exact fresh-oscillator collision map, perturbation tolerance. Specific material bath rates open. |
| 8 | MODEL SOLVED | Unbounded-spectrum obstruction, microcanonical full mixing and exact resonant collision decay; decoupling and nonmixing counterexamples. Arbitrary physical kinetics cannot be determined from spectral information alone. |
| 9 | MODEL SOLVED | Global optimal bounded signed-gap diagonal protocol, coherent finite-time pulse construction, finite-rate entropy-production lower bound. |
| 10 | MODEL SOLVED | Exact preparation/discharge/reset ledger and optimal diagonal work, coherent ideal mean-energy recovery. Actual controller/ancilla reset/transport overhead open. |
| 11 | MODEL SOLVED | First/second law ledger; full-rank preservation and both spectral-edge unattainability under bounded integrable GKSL dynamics. Singular or additional-pure-resource protocols outside theorem. |
| 12 | UNIVERSAL CLAIM REFUTED IN CLASS | Equal-exergy reversible cap, matched gap/rate/control finite-time counterexample to uniform superiority in diagonal class. No measured hardware comparison. |
| 13 | REFERENCE DESIGN CONSTRUCTED | Signed-gap spin store, collision channel and isolated coherent port, explicit leakage/reliability/finite-rate conditions. Specific material/geometry/device validation open. |

## Verification performed
- R01 historical baseline: `verify.py`, `exact_checks.py`, `make_figure.py`, original `local_results.json` and `exact_results.json` retained. Exact integer 256-dimensional spectral reflection residual 0; numerical spectral residual 1.865174681370263e-14 (not interval).
- R02 `OPENBLAS_NUM_THREADS=1 python verify_r02.py > results_r02.json`: executed, assertions passed. SciPy quadrature/root solves, SymPy exact algebraic identities, exact Fraction Taylor remainder certificate of unbounded oscillator tail and crossing number 11. Local environment Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, mpmath 1.3.0; platform recorded in results JSON. Numerical quadrature alone not an enclosure.
- `OPENBLAS_NUM_THREADS=1 python interval_r02.py > intervals_r02.json`: executed successfully. Analytic primitive evaluation in mpmath.iv (45 decimal digits), opposite time-bracket signs, monotonic Sigma enclosures, equal-exergy root bracket and strict comparison signs. Library-based interval verification, not a proof assistant certificate. Approximate first comparator root initially did not meet the proposed narrow bracket; corrected using high-precision root and reran all assertions. Exact root bracket verified rather than assuming numerical convergence.
- `make_r02_figure.py`: reproducible synthetic analytic curves. Figures have captions. `latexmk -pdf -interaction=nonstopmode -halt-on-error NAT_R02.tex`: successful; A4 portrait; final log checked for overfull boxes, undefined references and warnings. Rendered page thumbnails inspected.
- Exact model proofs are not inferred from simulations. All inputs dimensionless, no experimental values, no invented SI rates.

## External solvers
R01 Deepnote: project 2898221b-138a-472c-8610-cd75fd6e3d73, notebook 7e6def8a195242f0b299530d174d09b0, code block d980a1125773445cbeb15ad3fd9a453a, source hash sha256:04bbe2a5809e9472ecd8576f53cc58ccdde029807b6d56c4fca50d3d55dd5b64. Live execution rejected: "Your plan quota for parallel running projects has been exceeded. Please stop one of your running projects." No unrelated machine interrupted. No Deepnote run ID or output.

R02 GitHub: `jpk5jm748g-hash/Dr` metadata access succeeded, private, default main; `jpk5jm748g-hash/miracle-solver` metadata access succeeded, public, default main. Existing public `.github/workflows/solver-suite.yml` read successfully, blob SHA c2dd0f1cca588a102d646ff1a63db6bdd14aa93b; manual workflow_dispatch, standard ubuntu-24.04 runner. Connector exposes no workflow_dispatch operation, and the attempted workflow collection API GET was rejected by its allowlist. No GitHub commit, push, action run, job ID, or external numerical output created. No unpublished content exposed to public repository; no private paid or unverified-quota runner started. Mathematical proofs and relevant symbolic/interval calculations were performed locally. `optional_private_workflow.yml` provided as a manual replication template only; use in private repository only after confirming free allowance. External independent replication remains OPEN.

## Decisions / limitations
- R01 endpoints 0.2/0.8 and beta0*gap=ln4 retained. New bounded contact q in [0.1,0.9], constant Gamma, ideal endpoint quenches, coherent amplitude cap, fresh oscillator r=1/4 and theta=1/5, comparator p0=0.45 and p-=0.65 are explicitly chosen reference design parameters, not measured material constants.
- 100% finite-time result means mean-energy recovery in an isolated spin with ideal classical work drive, not zero real controller consumption or deterministic energy per shot. Full restoration gives no positive net work. Diagonal contact class necessarily loses work at finite time.
- Real devices need a specified accessible sector, bath couplings, gap-control bandwidth, power, heat and reset metrology. No claim of experimental device validation, peer review, universal hardware efficiency, or novelty priority.

Overall: stated reference-model theorems PROVED, numerical checks completed locally; universal hardware and independent external replication OPEN.
