# UQS R03 cumulative audit — 2026-12-01 KST

**PARTIAL / NOT GLOBALLY CLOSED.** R01/R02 mathematical corpus retained; R03 adds Sections 22–26, their proofs and reproducible certificates. Earlier status tables are historical snapshots, superseded in the specific domains below.

| Obligation | R03 verified scope |
|---|---|
| Hamiltonian correspondence and digital/analog emulation | CLOSED for the finite-isometry, bounded residual, and explicitly proved cutoff models; hardware calibration not supplied. |
| Product formulas and qubitization | CLOSED for stated generator/oracle assumptions. Exact native rational SU(2) ancilla-control certificate for R02 degree 14: 0.000818031296 vector error; 20,723,936 primitive ancilla rotations, 14 controlled forward walk calls, 7 inverse walk calls. No efficient full native walk compiler or physical gate verification. |
| Continuous models | Uniform finite-dimensional energy-class compression theorem and dimension obstruction; explicit massive free scalar on finite T^3, energy cutoff rank 997, 10 data qubits for exact cutoff encoding. In example E=1/10000, t<=1, m=1, L=2pi, Lambda=4, N=255: reset+dispersion bound 1003/120000 (<1%), excluding synthesis and hardware. Periodic nearest-distance singular pair coefficient quadrature proved with computable regular-part data. General interacting renormalized QFT, infinite-volume limits and unbounded-observable convergence OPEN. |
| Resource optimization | Exact robust minimum 100 primitive gates (BAB, r=6) among the three fixed R02 product-formula families with stated merged gate convention, t=1 and hypothetical 1e-6 per-gate half-diamond error. Ideal error upper 8768904539/10^12, total 8868904539/10^12. All 16 lower-cost candidates rejected using strict channel-error witness lower bounds, not failure of upper bounds. No unrestricted circuit/hardware optimum. |
| Noise and verification | Conditional Hoeffding bound for history-dependent bounded outcomes; joint-memory diamond hybrid ledger with explicit premises. Actual calibration, SPAM, leakage and measured hardware/energy data absent. |
| Large-scale certification | Finite-radius local-observable certificate for bounded-locality, bounded-degree Hamiltonians. Example radius 4 gives analytic 81/100000 upper bound. Global-state certification from local measurements is not generally possible. |
| Physical-law reconstruction | Local Pauli coefficient inference and sample bound from known support class, local preparation/readout and short-time dynamics. No unique universal law inference; arbitrary scalar energy and aliases remain. |
| Four geometries | Gaussian heat filter, T^3 Fourier cutoff, actual Z2/bundle twist, solid-torus boundary models retain their distinct justified roles. No unsupported topology equivalence or performance claims. |

## Provenance
- Local Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 / SymPy 1.14.0. R03 scripts rerun successfully. Exact integer/Fraction arithmetic determines all new finite ring acceptance/exclusion and spectral identities, rational native-control acceptance, and free-field state counts. Local dense comparisons for local observables and coefficient learning are ordinary floating point and separately labeled.
- R02 SHA-256 manifest audited before extension: all 23 entries matched. R01/R02 manuscript body retained within latest source, historical README/STATUS and code retained. No old PDF/source duplicated in slim archive.
- No new specialist external solver was required for these calculations. No GitHub upload or new external run; historical GitHub R02 standard-only symbolic test (commit 31e790bfab363af6824c8157730477b19ee92d46, run 46362596121) retained, not evidence of R03 external certification. No Deepnote reconnection.
- No device experiment, peer review, or proof-assistant kernel certification. The supplied rational alphabet is an ideal gate model, not a physical calibration. Resource and error bounds are not thermodynamic efficiency claims.

## Document QA
35-page A4 cumulative PDF; final LaTeX compilation completed without undefined references or overfull boxes. All 35 pages rendered and montage inspected. Reproducibility logs and SHA-256 manifest included.
