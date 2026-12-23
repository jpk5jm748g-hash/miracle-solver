# UQS R06 verification ledger — 2026-12-12 KST

**PARTIAL / NOT GLOBALLY CLOSED.**

| Obligation | R06 outcome |
|---|---|
| R05 input audit | 68/68 manifest entries matched before extension. R05 continuum generator rerun; matrix and result JSON match the archived bytes. |
| Energy-weighted compilation | Proved reference-assisted accepted-vector error bound. Full 997-state mapping, 27 padding labels, six-bit bucket phase, 125 logical / 189 routed gates. Exact phases for every label in both streams, restricted placement enumeration. Ideal error 0.007699763845673117; hypothetical gate eta=1e-6 total 0.007888763845673117. Omits offdiagonal transitions with bounded error on mean-energy class, not an all-state unitary certificate. |
| Interaction-preserving compilation | All 481 nonzero matrix pairs included. Exact row-sum/commutator certificate, RCCX columns, 492544 activation checks, 705 finite-block numerical comparisons. 85242 logical / 323466 routed gates; ideal bound 0.005616380103195514. No full 18-qubit native backend simulation, only exact gate algebra and finite-block consistency calculations. |
| Translation invariant interaction | Distinct bounded spatially smeared model, exact Haar momentum selection, 41 offdiagonal pairs. 11052 logical / 43088 grid gates; ideal bound 0.005552134240951763. Does not solve point-local renormalization. |
| Singular point contact | Positive self-adjoint form on H^1(T), effective uniform cutoff bound, exact coefficient enclosure, 128-dimensional matrix, 194 Strang steps; 53738 logical / 164706 grid gates. Ideal bound 0.008995909429491657. Nonrelativistic one-dimensional relative-coordinate model. |
| Resource lower bound | Exact restricted Walsh rotation-support lower bound (fixed encoding, time-linear angles, CX/Rz); 63 rotations attain count for bucket generator. Placement optimal only inside the selected 2x3 region/bridge family. No unrestricted optimality. |
| Law inference | Exact energy-constrained distance for a high-level commuting perturbation and query obstruction. No claim of arbitrary-law inference. |
| Hardware | Seven streams audited for subset syntax/count/adjacency; logical blueprint, sufficient gate noise budgets. At eta=1e-6 only economy meets total 1% bound among new grid streams. No real state preparation/encoder/reset/decoder realization, calibration, fabrication, leakage, noise tomography, physical timing or energy measurements. Ideal rational angles; backend rounding to be budgeted. |
| General local relativistic interacting QFT | OPEN. Model-specific construction, counterterm matching, operational convergence rates and efficient encoding not established in general. |
| Universal resource/energy optimum | OPEN. Exact finite-resource universality on all unbounded inputs faces earlier proven obstructions; no universal quantitative optimum proved. |

## Provenance and limitations
- New work uses ordinary local integer/rational arithmetic and standard NumPy/SciPy; no specialist external solver needed, no new GitHub Actions execution, no Deepnote. Prior R02 GitHub status and historical log excerpt retained, full old remote job log not newly recovered. No private/public repository or Drive write in this turn.
- Numerical finite-matrix comparisons are diagnostic, not rigorous interval propagation, formal proof-assistant checking, hardware measurements or proof of quantum advantage.
- New 58-page A4 cumulative paper retains prior mathematical sections, adds Sections 40–44, includes logical blueprint. Historical full abstract text retained; prior cumulative PDF and LaTeX superseded. No peer review or verified novelty priority.
