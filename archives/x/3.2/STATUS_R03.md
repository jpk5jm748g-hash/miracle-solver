# QTUR R03 cumulative verification — 2026-12-01 KST

## Baseline and preservation
- Canonical input: QTUR_R02_SLIM_CUMULATIVE.zip. All 13 SHA-256 entries matched after extraction. The separately mounted R02 folder lacked six support files; the complete archive, not that partial folder, was used. R01 and R02 source content, figure, numerical output and Deepnote record preserved; original verification scripts rerun in a temporary directory, all assertions passed. Only one cumulative authority manuscript is shipped.

## R03 analytic closures (within the stated domains)
- Unique binary minimizer for fixed triangular discrimination and one-direction KL: exact global lower envelope, existence, uniqueness, strict monotonicity, convexity and endpoints; quadratic minorant via fourth derivative and Hermite interpolation. CLOSED.
- Calibrated multivariate forward-KL optimum for all compatible moment data, including singular covariance and regular separable Hilbert-space operator extension: CLOSED. Commuting attainment, not arbitrary fixed noncommuting device attainment.
- Physical finite-time Gibbs ramp / energy-conserving SWAP attaining the forward KL ledger with a spent finite thermal ancilla: CLOSED for the specified ideal control family. Reverse ramp/reset cost accounted separately; not a free resource or an arbitrary sensor implementation.
- Finite-bath marginal spectral Legendre cost, bandwidth-only Carnot gap, coupling-limited extraction rate: CLOSED as bounds for specified initial product Gibbs baths and cyclic ledger. Joint reachability cannot be deduced from marginal minimization.
- Global two-qubit mean-work, efficiency and minimum entropy optimum over arbitrary Hermitian interaction-picture controls with a fixed norm cap and ideal switching: CLOSED. Full finite-spectrum reachable mean-energy polygon for a direct two-bath unitary (no catalyst) at sufficient control duration: CLOSED by Schur–Horn. Short-time multilevel and variance-/Fisher-constrained arbitrary control not solved.
- Distribution-free finite-sample confidence certificate for fixed categorical measurements and independent repetitions: CLOSED. Synthetic example only.

## Actual local verification
- Exact Fraction interval at q=9/25: a in (0.9013737594,0.9013737597); L in [0.730626729801,0.730626730765], width < 9.64e-10. 160-term positive-series bound and rational sign tests.
- 2000 general record pairs, 100 noncommuting quantum pairs, 100 moment-equality constructions, 100 explicit SWAP/work ledgers, 300 finite-bath permutations (100 positive engines), 250 arbitrary two-qubit controls (99 positive-work), all assertions passed. Global two-qubit attainment max residual 4.996003610813204e-16. These are floating-point stress tests, not proofs or interval certificates.
- R01/R02 replay completed; original result JSONs retained, not silently replaced. R01 Deepnote success run fb6f9170-2329-4c27-a532-62e0edf09dbb retained. R03 uses local exact rational and small-matrix computation. No new Deepnote connection, GitHub upload, commit or Actions execution; specialized solver unnecessary. R02 optional manual CI retained; R03 optional manual CI included, unexecuted. No claim of external verification in R03.
- PDF: A4 portrait, 32 pages, three compile passes, no final undefined references or overfull boxes; rendered contact sheets inspected.

## Remaining physical and literature obligations
- No general fixed-hardware optimization for arbitrary short-time multilevel controls, simultaneous precision/variance and power constraints, measurement/controller implementation, or real reservoir replenishment cost. No full quantum apparatus or laboratory run. Finite-resource ideal models cannot be identified with every physical device.
- Targeted literature audit includes Harremoes–Vajda (2011), Tajima–Hayashi (2017), Honma–Vu (Oct 16, 2026), Rubino–Brukner–Manzano (June 11, 2026). No exhaustive priority claim; abstract-level comparisons do not certify novelty.
- Solver numerics near q=1 require arbitrary precision; mathematical theorem covers the entire range. The worked finite-sample confidence example is synthetic and its entropy value is floating point; the theorem is analytic.
- Overall universal hardware and experiment objective NOT CLOSED. Exact forward and symmetric statistical optimization and specified two-qubit mean-control optimization CLOSED.
