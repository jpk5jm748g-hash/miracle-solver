# R05 cumulative verification ledger — 2026-12-02 KST

Authority: QOT_GTSM_R04_20261201_SLIM_CUMULATIVE.zip. All 20 entries in its SHA-256 manifest passed before extraction/editing; original R02–R04 extensions and all inherited code/figures/results retained. Prior status recorded as STATUS_R04.md. Main manuscript version/abstract/bibliography updated; R05 extension appended. No priority claim beyond the explicit derivations.

## CLOSED for the declared mathematical models
- Dissipative pump-vacuum-projection overlap theorem for the mechanical-counterrotating two-optical-mode residual. Finite protocol starting from common stationary Gaussian linear signal state, 0/1 signal, independent vacuum external background, internal microwave/mechanical occupancy <=6.2e-6, pump bath vacuum. Exact rational stationary covariance, global Sturm positivity for response transfer caps, rational fourth-moment error bounds. Squared nonlinear-versus-linear fidelity >=0.99992851 forward, >=0.99986514 reverse. These are not input-target conversion fidelities. Assumes the normal local-Markov realization (not a proof of its unbounded microscopic existence); optical sum-frequency interactions omitted.
- Sharp arbitrary finite passive network pointwise mediator-noise/efficiency Pareto frontier under R03 partition and budgets, independent thermal mediator with uniform occupancy, all other unused ports vacuum for attainment. Minimum input-referred noise 4*n_m/A. Proof includes scalar attaining construction and cap optimum. Extra independent thermal baths only worsen the converse.
- Loss-weighted logarithmic reflection sum rule and absolute port-rate bandwidth converse. Not an attainment proof for the finite absolute-resource minimax.
- Exact reduction of pointwise passive network capacity optimization to one scalar loading ratio for the mediator-only thermal environment; exact rational 78-cell adaptive enclosure [8.11496084,8.12132401] qubits/mode, lower witness U=1141. This is a distinct model from R04's fixed-channel examples; individual exact thermal-channel capacity remains unknown.
- Two-site optical doublet splitting and differential coupling, retuning and damping-mixing relations; closed-reference spectral residual-to-overlap bound with explicit boundedness and gap prerequisites. No finite physical device solution.

## OPEN / not certified
1. Actual finite open 3D chip and joint material, radiation, mechanical, optical, piezoelectric, thermal and fabrication certification. DEVICE_ACCEPTANCE.md lists missing inputs. The doublet is a lumped candidate, not a fabricated layout.
2. Full microscopic nonlinear dynamics including extra optical self-couplings, high-carrier-frequency terms, reservoir derivation and non-Markov noise; unbounded normal-Markov realization existence/convergence and nonlinear steady-state preparation not proved by the R05 comparison. Actual input-target fidelity combining finite readout and all these effects not computed.
3. Arbitrary topology finite absolute-resource minimax at fixed bandwidth, detunings, material and pump constraints; new logarithmic converse and pointwise frontier do not solve this.
4. Exact regularized quantum capacity of general thermal attenuators; the positive enclosure width is not a proof of equality.

Overall NOT CLOSED. R05 is an analytic/local exact arithmetic advance, no GitHub external solver run, commit, device FEM or physical measurement. The finite model needs defensible geometry and material/loss data; synthetic inputs would not certify manufacturing. No Deepnote or paid compute used.
