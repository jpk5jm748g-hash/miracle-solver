# UQS R05 verification ledger — 2026-12-03 KST

**PARTIAL / NOT GLOBALLY CLOSED.** All closure labels below are scoped to the defined models and mathematical hypotheses; they are not device claims.

| Obligation | R05 verified scope |
|---|---|
| Finite Hamiltonian embedding, product formulas, qubitization | Prior R01–R04 derivations retained. |
| Ring circuit | Exact parity BFS minimum eight CX per specified block; improved 52-gate signed product ideal error <=1361868347/250000000000; total <=1374868347/250000000000 with hypothetical eta=1e-6; action 3.717114. Not global circuit optimum. |
| Gray GQSP | 10 qubits, 5888 gates, same t=5/46 as R04, ideal bound <=766480219/1e12. Exact 24 basic gate columns and 256 selector logic conditions; numerical initialized isometry comparison separately. |
| Finite rotation library | 7063 gates, 98 distinct signed angle/axis pairs used, ideal bound <=768577181/1e12. Not comparable to Clifford+T counts or R04's distinct rational fixed alphabet. |
| Device logical blueprint and routing | 2x5 nearest-neighbor graph; 6235 logical gates after exact inverse cancellation; 848 swaps, 8779 routed gates, 4448 CX, unit dependency depth 5845. Same ideal bound; hypothetical eta=1e-6 total <=0.009547577181; remaining error margin 0.000452422819. No measured eta, actual pulse times, electromagnetic layout, fabrication, drift, leakage or real energy data. |
| Finite positive quartic lattice | Ideal fixed-range compression memory upper 24 and lower 19 data qubits (for R04 example E=3 and 1%); upper is spectral existence, not effective synthesis. R04's 84–86-qubit sufficient Fourier construction retained. |
| Interacting continuum | Explicit bounded smeared cosine perturbation of massive scalar Fock space on T^3, infinite momentum support. Energy class E=1e-4, T=1, g=1/20, Lambda=4: 997-dimensional compression, 10 data qubits, full coefficient error <=1e-12, ideal uniform channel error <=0.005512500001. 705 spectator blocks, largest 27. Numeric vacuum evolution only; no full field gate compilation, no general renormalized local QFT. |
| Continuum transfer | Strong resolvent/finite-column energy-class uniform convergence and time mesh test, with specified domain hypotheses; no universal effective convergence rate. |
| Physical law inference, verification and ultimate efficiency | Prior local Pauli inference, tomography and identifiability limitations retained. Arbitrary-law reconstruction, universal efficient full-scale verification, unrestricted resource optimum and actual device/energy measurements are not closed. |

## Provenance
- R04 ZIP SHA-256 verification: 48/48 entries matched before extension. Prior data and code retained; historical READMEs and STATUS snapshots preserved. R05 additions in sections 33–39; only latest cumulative PDF/source in slim archive.
- `R05_REPLAY.log` captures actual successful reruns of all five R05 certificates, plus environment and input audit. Floating numerical propagation is not rigorous interval propagation, and no external solver run is represented by it.
- R02 GitHub standard symbolic-identity smoke test and Deepnote quota failure retained; no new external specialist solver needed for these R05 local finite searches and arithmetic. No public upload, no new GitHub execution, no Deepnote connection.
- Final A4 PDF 50 pages; compilation completed with no undefined references or overfull boxes; 50 pages rendered and montage inspected. No peer review, formal proof-assistant kernel verification, hardware experiment or fabrication signoff.
