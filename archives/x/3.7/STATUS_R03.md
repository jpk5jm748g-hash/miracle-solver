# NAT R03 — cumulative authority / verification ledger
Date: 2026-12-01 KST. R02 baseline archive extracted and all 19 entries listed in its SHA-256 manifest verified. R01/R02 theorem content and original data/figures retained, R02 abstract/title/conclusion superseded, old PDF omitted. Historical external solver status is preserved in STATUS_R02.md.

| Task | R03 status | Evidence / unresolved obligation |
|---|---|---|
| 1 | PROVED | Entropy conventions distinguished, finite canonical and shell results; not a universal resolution of the convention debate. |
| 2 | PROVED | Finite Gibbs existence, trace-class criterion and interacting pressure limit. |
| 3 | CONSTRUCTED | R01 noncommuting finite Hamiltonian retained; R03 commuting interacting Ising torus and explicit local quantum channel. |
| 4 | PROVED | Inversion alone does not establish Gibbs equilibrium. |
| 5 | PROVED | Energy-preserving product-Gibbs exchange identity. |
| 6 | PROVED | Canonical thermodynamic potential identities and signed extrema; interacting pressure differentiability in specified regime. |
| 7 | MODEL SOLVED | Size-independent interacting heat-bath gap and explicit upper/lower mean inversion lifetime, high-temperature Gibbs uniqueness and local dynamical limit, local GKSL coherence estimate. Noncommuting local thermalization gap and material rates remain OPEN. |
| 8 | MODEL SOLVED | R02 exact unbounded oscillator collision model; spectral obstruction independent of dynamics, no universal leakage rate. |
| 9 | MODEL SOLVED | R02 bounded diagonal control optimum; R03 explicit finite ladder, local energy-conserving Ising reflection gates and general finite spectral-reflection dilation. |
| 10 | MODEL SOLVED | Exact battery entropy and correlation ledger; explicit battery initial exergy and controller/bath accounting. Actual timing, routing and material overheads OPEN. |
| 11 | MODEL SOLVED | R02 rank preservation; finite full-rank deterministic positive work no-go; finite joint free-energy identity. |
| 12 | UNIVERSAL ADVANTAGE NOT ESTABLISHED | Prior equal-exergy cap and finite-rate ordering reversal retained. New 8-spin counterexample to equating energy with marginal battery exergy; large-system incremental exergy bound not a device comparison. |
| 13 | REFERENCE DESIGN CONSTRUCTED | Explicit local model, serial pulse schedule, reliability, stochastic missing-gate and diamond error bounds. Actual material and controller integration OPEN. |

## Exact executed checks
`python verify_r03.py > results_r03.json` completed successfully on Python 3.13.5. 2048 exact directed detailed-balance tests, 25600 exact local gate energy/involution tests, 256 full forward/reverse trajectories. All arithmetic for tests and bounds uses Fraction, including logarithm remainders; decimal displays rounded outward. First test incorrectly expected positive marginal battery exergy for the 8-spin example; the assertion failed. The exact result is negative, and corrected code verifies this fact. No contrary result suppressed. Large-system bounds are analytical, not full Hilbert-space simulations. L=64, N=262144, M=786432, K=atanh(0.1), gap >=0.4 Gamma, mean inversion lifetime <=9.222198635285/Gamma, idle inversion guaranteed for Gamma*t<0.025. Incremental battery exergy ratio >=0.999139792720 in ideal isolated model; >=0.998095870940 for missing-gate probability <=1e-4. This does NOT include the initially pure ladder's preparation cost in its denominator; the exact investment is separately accounted in the manuscript. Exact mean-energy ratio 1 is not deterministic work or zero controller cost. Single-port serial operation needs N/2 local gates, battery has 2M+1 levels; no claim of extensive power or hardware feasibility.

## Compilation and integrity
`latexmk -pdf -interaction=nonstopmode -halt-on-error NAT_R03.tex` succeeded, A4 30 pages. No overfull/undefined-reference warnings in final build log. All pages rendered with pdftoppm and inspected as contact sheets. Source, latest PDF, prior verification scripts and results, new exact-rational script, README and manifests retained. Old PDF and transient build files excluded from slim ZIP.

## External execution
R01 Deepnote quota denial and R02 GitHub no-dispatch/free-private-run uncertainty remain as in STATUS_R02.md. The new elementary rational checks and proofs do not require a specialized numerical or formal solver; performed locally using Python standard library, per user solver policy. No new GitHub action, repository mutation, commit SHA, job ID or external computation is claimed. Optional private replication workflow updated but not executed. Independent external replication remains OPEN. No unpublished research uploaded publicly and no paid compute used.

## Decisions and limitations
- New reference model is commuting Ising nearest-neighbor interaction, not the earlier noncommuting transverse-field model. Even torus with unique bonds; fixed high-temperature condition d*tanh(K)<1 for uniform mixing; general low-temperature/noncommuting uniform local gap not proved.
- All rates, couplings and design sizes are mathematical reference choices; J, Gamma, gamma and g not assigned material-specific SI values. Gate failure model is missing-pulse-only. Independent arbitrary errors bounded separately.
- Finite ladder output is correlated with source. Reversal restores the joint state only if those resources remain available. Pure battery initially consumes preparation resources. No physical device or actual 100% system efficiency certified.
- No experiments, hardware power metrology, measured comparison, or peer review. Material-dependent accessible-sector leakage, bath spectral densities, routing, timing controller and reset costs remain open. Overall: stated reference theorems PROVED; general physical implementation, noncommuting local scaling and external replication NOT CLOSED.
