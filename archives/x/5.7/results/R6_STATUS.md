# R6 exact local proof and simulation ledger
24 November 2026 (KST) | Han Jae Jun | Chungnam National University

## Exact mathematical results — CLOSED in stated domains

1. R1–R5 local identities and rational six-dimensional symmetry/Lie-rank frontier retained. R5 original input archive and all payload hashes verified.
2. Local thermodynamic dynamics: uniform Lieb–Robinson estimate in the local-unitary interaction picture gives norm convergence for each bounded even local observable at finite delay, including the absolutely summable local response to a uniform probe. State-expectation convergence requires the specified local convergence of initial states. No uniform long-time estimate or dc limit follows.
3. Full local Holstein half-filled square completion: H >= T_min + (U-2g²/(hbar Omega))Q in the fixed particle sector. Exact finite density-matrix dual for simultaneous bounded-observable constraints. This is not necessarily a reachable pure-state optimum.
4. Selected-mode boson cutoff: exact Duhamel leakage formula and factorial Dyson-tail bound for a common finite-support initial state. A numerical sampled leakage integral is not itself a rigorous upper quadrature enclosure.
5. Matched Gibbs relative-entropy identity and Pinsker bound, exact stationary cyclic weak-probe work coefficient, and passivity for positive-temperature Gibbs. No Gibbs approximation assumed for the actual state.
6. Specified ring Davies/Pauli bath: connectivity follows from the R5 full Lie rank, detailed balance gives strictly positive relaxation gap and the exact exponential bound. The gap value is numerical and the rates are prescribed, not measured.
7. R5 archived 40-segment waveform: exact arithmetic certificate using 800 steps, degree 34, 100-bit outward fixed-point intervals, exact initial residual and characteristic-polynomial isolation; analytic Cauchy tail, unitarity summation. Initial error <= 4.797e-13, rounding sum <= 2.257e-25, Taylor tail sum <= 1.10331e-11, final state-norm error <= 1.152e-11. Final D center .24492885663811184, error <= 1.152e-11. Kinetic excess <= 2.053e-13 t_h by PSD seminorm. Specified decimal D target mismatch <= 3.651e-8. Exact rational enclosures are in r6_control_certificate.json. No certified quadrature of work or true R4 target is implied.
8. Exact field-squared formulas for Gaussian and cubic-smoothstep phase; gauge-dressed local photoemission positivity/Parseval particle sum; Maxwell sheet response in stated optical geometry.

## New floating-point checks — PASS, not interval-certified

- Full half-filled L=4,6,8 rings, 3D cube 4900 electronic states, selected-mode M=3,5,7 (14,700 / 24,500 / 34,300). At the identical 4-site resonant drive, ring D_f = .24492882/.10282971/.10210210. Equilibrium finite-ring gaps = 5.991359/5.358127/5.185842; cube gap 7.796758 for U=12 and twists pi/2.
- Cube dominant approximate Lanczos line 11.5383143; nine Gaussian pulse combinations at this carrier. Electronic D_f=.10710172 at A=.42,tau=.85. Selected-mode M=7, same pump: D=.0412274393 -> .1071196583; spin=.10686136 -> .06703136. Delta T=1.453830642, Delta U=6.325653022, Delta phonon=.058822432, Delta ep=.008398998. Integrated work 7.846705123, endpoint minus integrated residual -2.90e-8 t_h. Mode cutoff sampled leakage .024888749 at resonance, not an interval-certified full-oscillator error.
- Coherent cube weak probe: maximum tangent vs finite difference discrepancy 5.291e-8. No dc conductivity inference.
- Energy-matched same-sector Gibbs: beta=.1087492747; trace distance .7394713543, relative entropy 1.3174370718; pumped vs Gibbs D .2558867223 vs .1883658120. Negative perturbative cyclic-probe work at some frequencies. No finite-probe gain certification.
- Reversible ring bath: numerical gap 1.7561110584, final trace distance 5.55e-8 at 12/gap, bound 4.733e-4, heat 6.1482772523, D_f=.0330081651, spin=.1529281009. All specified model checks passed.
- R5 shaped field-squared cost 1467.435802 vs Gaussian 5.0567152 (ratio 290.19546). The internal electronic cost ratio is not optical efficiency. Illustrative local-vacuum field conversion is not incident fluence.

## Remaining exact local interfaces — NOT CLOSED

- Initial bulk Mott phase / thermodynamic gap: the 1D ring sequence and one 3D cube do not supply a uniform half-filled 3D gap or a thermodynamic ground-state proof.
- Bulk photoinduced transport: no uniform-in-delay estimate or proof that the low-frequency dissipative conductivity remains positive (or a nonzero nonnegative ballistic coefficient) after the thermodynamic limit. Finite-time response and photocarrier creation are established, not this limit.
- Simultaneous 3D local multimode phonon, actual material parameters and orbital-exchange seam: general local theory covers bounded intersite terms; the 3D numerical benchmark has a single selected mode and static U(1) twists, not the previous dilute orbital-swap seam. No material-calibrated lattice dynamics or recovery rate.
- Peak-field/bandwidth/incident fluence constrained control: R5 proves dense unrestricted finite-sector reachability and exact waveform near the internal frontier; no proof of global optimum under external field constraints. The measured field-functional ratio explains why a separate optimization is necessary.
- Experimental validation: formulas link model responses to local photoemission and thin-sheet optical measurements; no material-fit, experimental switching threshold, or measured dc limit.

## Artifact checks

R1–R5 scripts/results and historical fresh logs retained; original checksum manifest verified. Four new R6 scripts actually executed and passed. Exact integer certificate retained with rational bounds. A4 PDF compiled twice; all page thumbnails visually checked, figures and captions present. ZIP integrity and file hashes checked after packaging. No asynchronous work remains.

**Status: LOCAL THEOREMS AND CERTIFIED FINITE CONTROL CLOSED; FULL THREE-DIMENSIONAL BULK PHASE CLAIM NOT CLOSED.**
