# R01 status — 2026-11-28 KST

## Mathematical verification
- CLOSED (defined elastic two-terminal scattering class): self-duality, paired drain transmission spectrum, one-drain-orbital no-go, sharp channel-parity envelope for all positive integer mode counts m,n, reciprocal rectangular construction, finite Hermitian on-shell realization, unbalanced full-transmission/full-polarization criterion.
- CLOSED (defined class): optical rate contrast bound and passive absorptance bound; global lead equilibrium cancellation; elastic entropy production; balanced and unbalanced throughput Pareto bounds.
- CONDITIONAL: Pauli expansion and projected tight-binding model; Gaussian regularization, periodic Bloch decomposition, genuine Möbius and solid-torus holonomy, vibronic and correlated mechanisms, proposed observables.
- OPEN: quantitative molecular Hamiltonian parameter extraction, rigorous continuum projection error, many-body/inelastic closure, realistic contact/bandwidth/stability constraints, mechanism identification with calibrated data, thermodynamic efficiency with a specified load and full resource ledger.
- Overall: NOT CLOSED. 100% polarization and 100% incident throughput are algebraically attainable together for m<=floor(n/2) at one energy; no claim of 100% thermodynamic efficiency or actual molecular achievement.

## Deepnote external solver
- Existing project: Icy Moons R5 — SeaFreeze and PDS verification (running Basic CPU, reused without starting a new machine or stopping another research job).
- Project ID: `4fac552a-e9cd-45c1-a694-b13562c469fc`
- Separate notebook: `54e348ef13114028bc3305a90fa4ab0e`
- Block: `aa6eeb0831b74bc49ef65857a38e3c01`
- Run: `5d0bacd8-ac89-4c12-9066-9caf049b557f`
- Submission accepted (live mode, selected block only).
- Latest observed status: running; no completed output or snapshot returned.
- Planned cases: 966 analytic-envelope samples + 600 random reciprocal matrices + 1 Cayley witness + 101 energies (3 ladder variants per energy). These are planned checks, not reported passes.
- Numerical external verification: UNCONFIRMED. No local substitute transport run was performed. Python syntax checked; PDF generated and rendered locally. The analytical proof does not rely on a solver.

## Decision log
- R01 selected as the first current-conversation version; no prior authority artifact was supplied.
- Chose spin-degenerate normal leads and elastic coherent dynamics for the exact theorem; generalized to arbitrary positive orbital channel counts analytically.
- Chose a dimensionless two-strand six-rung ladder and a wide-band coupling for numerical benchmarks, not a material-specific fit.
- External execution shared the existing machine, in a separate notebook; no new project or machine was created.
- Author affiliation follows established manuscript convention; contact email, authorship approval, institutional endorsement and conflicts of interest must be verified before submission.
