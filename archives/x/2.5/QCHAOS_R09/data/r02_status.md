# QCHAOS R02 — closure audit (30 November 2026 KST)

R01 archive integrity: supplied ZIP extracted and all original manifest entries verified. R02 uses the verified archive as authority and preserves the R01 source body, data, figures and solver records; only the cumulative manuscript and current README/STATUS/manifest supersede earlier versions. See data/r01_status.md.

## CLOSED (precisely stated mathematical domains)
- R01 Pauli support tomography, Boolean inversion, finite-range LR, classical discrimination and mixed-gauge recovery, exact finite-dimensional recovery SDP.
- R02 arbitrary finite-dimensional CPTP recovery primal/dual SDP, complementary-channel fixed-input fidelity duality, perfect recovery iff environment decouples, Kraus scalar conditions, quantitative trace-distance bounds, arbitrary fixed-gauge causal recovery.
- Exact optimum for Pauli noise; five rational primal/dual examples.
- Exact Haar/Clifford support Markov transition, stationary law, explicit finite-graph mixing estimate and expected recovery. Exact individual optimum and stationary distribution of optimal fidelity for connected local Clifford circuits. Stationary-time-first, volume-second limit proved; no order-of-limits interchange.
- Compatible fixed-time infinite-volume finite-range Hamiltonian dynamics and local observable limits; bounded-degree Poisson circuit finite influence estimate.
- Exact norm-normalized thermal strip/derivative bound (not a proof of a conventional factorized physical Lyapunov exponent for every H).
- Unrestricted all-Hamiltonian ETH and universal scrambling refuted; exact conserved-overlap obstruction; exact commuting l-bit logarithmic-cone upper bound.

## VERIFIED COMPUTATION
- Local exact integer propagation: 4 graphs, 588 nonempty support states summed across graphs (15+63+255+255), 7,036 directed nonzero transition entries (95+543+2815+3583), 484 time points, exact normalization and detailed balance. Four anticommuting-pair counts and five Pauli noise rational certificates. Spectral gap estimates are floating point, not certified eigenvalue intervals.
- External GitHub Actions: public generic reference workflow only, commit 13f47da664986a283751604b803da55035ed48a6, run 46362628849, job 141661006512, success. Python 3.14.4, standard hosted Ubuntu 26.04.1. Exact 15- and 255-state checks passed. No public manuscript upload; private Dr was not modified. Isolated public branch, no merge. No paid runner requested.
- R01 Deepnote ED and barrier run logs remain in archive; earlier CVXPY failure remains documented.

## OPEN / NOT CLAIMED
- Generic symmetry-resolved deterministic Hamiltonian RMT universality (a precise model family and scaling must be specified); strong ETH for nonintegrable classes; stability of MBL under noncommuting perturbations; generic chaotic butterfly velocity and conventional thermal MSS saturation; resource-constrained optimal recovery/control; hardware validation and bibliographic priority of the combined results. Counterexamples rule out universal positive chaos and universal thermalization as stated over unrestricted systems, not all restricted conjectures.
- Proofs are mathematical derivations, not proof-assistant formalizations. No experimental validation, no universal physical 100% efficiency claim. The 100% fidelity target is attained exactly when the proved recovery criterion holds.

## Packaging
- One cumulative A4 authority PDF, 23 pages; LaTeX and figures; original R01 plus R02 code/data; GitHub source and observed log excerpt. Compiled with latexmk, all pages rendered and visually checked at montage scale; no overfull boxes or undefined references in final log. Latest archive only, no duplicate R01 PDF.
