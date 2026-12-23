# R01 proof and execution status — 2026-11-28 KST

Overall: PARTIAL / NOT GLOBALLY CLOSED. Manuscript and reproducibility bundle completed. Universal optimal physical simulation is not established.

| Obligation | Status | Scope |
|---|---|---|
| 1. Hamiltonian correspondence | CLOSED (specified class) | Finite-dimensional isometric embedding, bounded residual |
| 2. Digital and analog | CLOSED (comparison) | Explicit Pauli rotations; analog hardware conditional on invariant encoding or residual |
| 3. Algorithm error | CLOSED (specified class) | Lie/Strang/Suzuki proof, qubitized Chebyshev and Bessel tail; efficient QSP synthesis imported, no independent phase compiler |
| 4. Continuum/cutoff | CLOSED (specified models) | Strong finite-state approximation existence; bounded-potential periodic Schrodinger and driven boson; general singular interacting QFT OPEN |
| 5. Resource lower bounds | CLOSED (specified models) | Dimension, exact gate parameters, graph depth, bounded energy speed, oracle no-fast-forwarding literature; global approximate lower bounds OPEN |
| 6. Noise and verification | CONDITIONAL | Composable channel assumptions and calibrated measurement bounds; hardware not measured |
| 7. Large-system certification | CLOSED (witness and counterexample) | Gapped parent energy witness; GHZ obstruction; general efficient unconditional certification OPEN |
| 8. Optimal simulator | PARTIAL | 2048 finite candidates, exact rational bounds, 344 feasible under hypothetical errors, 13 Strang steps / 364 gates. No all-architecture optimum |

Local deterministic floating-point checks: PASS (three product-formula models x seven step counts; six polynomial degrees; walk identities; periodic grid dispersion; twisted hopping; Gaussian tail; driven oscillator; Hamiltonian inversion; gate-level matrix). Exact rational arithmetic: PASS, as specified in `exact_certificate.json`. No interval-certified matrix numerics.

Deepnote external solver: notebook and block created; live run request BLOCKED_QUOTA. No run ID or output. Other projects were not stopped. No device run.

Fundamental restriction: no finite-dimensional isometry from an infinite-dimensional input Hilbert space. Uniform finite-resource exactness for every such input is not a valid finite-encoding demand. Additional research must specify effective model reductions, access, resource constraints and operational inputs.
