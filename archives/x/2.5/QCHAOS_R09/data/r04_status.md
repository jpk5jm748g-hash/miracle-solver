# QCHAOS R04 — cumulative verification status
Date: 2 December 2026 KST

## Baseline and preservation
- R03 ZIP SHA-256 verified against the delivered sidecar; all 50 internal manifest entries passed.
- 46 baseline files remain byte-identical (excluding the superseded main PDF, main LaTeX, README, and STATUS). R03 status, archive hash, and audit are preserved in data/. R01/R02/R03 source sections, code, numerical outputs, figures, and historical external run metadata remain intact.
- One cumulative A4 portrait PDF, 45 pages. The earlier PDF is superseded, not duplicated.

## R04 CLOSED — precise mathematical scope
1. Uniform all-eigenvector diagonal concentration in a Haar basis of any prescribed shell with bounded observables (arbitrary prescribed eigenvalues). Nonlocal ensemble; not deterministic local strong ETH.
2. Explicit local dyadic cluster Hamiltonian: simple equally spaced spectrum, exact one-/two-site maximal-mixing marginals of every eigenstate. Disproves implication from restricted diagonal typicality to RMT, not a counterexample within a rigorously chaotic class.
3. Positive directional ballistic lower bound, exponential lower-tail and upper cone, and exact mixed-gauge half-space recovery formula for the 3D Poisson Clifford circuit; Haar gives the same mean support process.
4. Entire Fejer strip approximants, exact finite-dimensional Gibbs OTOC realization with its actual disconnected normalization, and asymptotically sharp normalized MSS logarithmic rate on diverging time intervals. Direct sums may be nonlocal and normalization may vanish; no proof of conventional thermal factorization or local many-body maximal chaos.
5. Complete conserved dressed l-bits and all-time logarithmic cone for a constructed finite-depth dressed commuting family, including physical noncommuting Pauli decompositions. No generic stability under arbitrary perturbations.
6. Exact quotient, minimum graph-matching layer depth and all-budget optimal entanglement fidelity for mixed-gauge Clifford encoding and specified Clifford-only decoder without ancillas or measurements. Native gate decomposition may change cost; no general CPTP resource complexity claim.

## Executed local verification
Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. `code/r04_verify.py` completed; raw results and stdout in `data/r04_results.json` and `data/r04_local_run.log`.
- 720 symplectic transformations and all 25 two-site patterns: exact orbit tests PASS.
- Eight path/ring instances (3–6 qubits), 18,420 total exact quotient states and BFS predecessor checks PASS. Worst depths for 6 sites: path 6, ring 4 arbitrary two-qubit-Clifford matching layers.
- 32,736 cluster basis states across n=5,...,14; exact dyadic spectrum and stabilizer support checks PASS.
- Haar QR probes in d=16,64,256,512: illustrative floating point checks.
- Five finite Gibbs block constructions: maximum block trace discrepancy 9.4373e-16, highest sampled derivative ratio 0.9465450555. Numerical M=16m differs from exact asymptotic M=m^4; tiny Fourier coefficient filtering and FFT are not certified strip approximations.
- Dressed 6-site models at three angles, four times: max conservation residual 6.6787e-16, max OTOC discrepancy 9.4369e-16; sampled physical log-cone bound violations zero.
- 3D rate-one Poisson support process: 96 seeded trajectories, four time points; at t=3 mean right coordinate 5.6667, analytic mean lower bound 1.8. Monte Carlo is not proof or interval-certified uncertainty.

## External solver disclosure
No new external professional solver was necessary for the analytic proofs and ordinary local integer/linear-algebra computations. No new GitHub commit, run, or Deepnote job. Historical R01 and R02 execution metadata preserved; R02 public standard reference run 46362628849, commit 13f47da664986a283751604b803da55035ed48a6. No new research material published.

## OPEN — general problem not closed
Deterministic extensive local chaotic RMT universality; strong diagonal and off-diagonal ETH in a specified local chaotic class; exact 3D/deterministic butterfly speed; generic noncommuting perturbation MBL stability; conventional physical MSS saturation with local dynamics and uniform factorization/error scaling; arbitrary resource-constrained non-Clifford synthesis, hardware validation, bibliographic priority and independent/formal verification. R04 solves the stated models and sharpness problem only. Overall PARTIALLY CLOSED. No experimental data or formal proof-assistant runs claimed.

## Build audit
Latexmk PDF build successful; 45 A4 pages, no overfull boxes or undefined references in final log. All pages rasterized and visually inspected in four montages. SHA-256 manifest covers all files except itself; external ZIP sidecar verifies the archive. Source data and figures retained; no transient LaTeX build intermediates in archive except explicitly archived logs.
