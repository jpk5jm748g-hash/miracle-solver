# QCHAOS R03 — cumulative verification status
Date: 1 December 2026 KST

## Authority and preservation
R02 input ZIP SHA-256: `ec73f11c23006bf3b3b704332ca0f3e10a512faf361ba986ed1e567297b6ff8a`. All 36 entries of the R02 internal manifest verified. R01/R02 derivations, source inputs, figures, raw outputs and solver records preserved. Current main manuscript, compiled PDF, README, STATUS and manifest supersede the earlier authority. Historical status files remain under data/. One cumulative A4 PDF (34 pages); no duplicate older PDF.

## CLOSED (stated domains only; analytic derivations)
- All R01/R02 closures recorded in data/r01_status.md and data/r02_status.md.
- R03 local trace concentration for bounded overlapping terms, symmetry-resolved central-shell weak ETH, existence of typical central shells, and explicit translation-invariant noncommuting exceptional eigenstate disproving unrestricted strong ETH.
- Finite-dimensional GUE connected form factor and uniform finite-window correction to the sine-process ramp.
- Exact 1D independent Haar/Clifford brickwork mean support endpoint law, Clifford optimal recovery front, Gaussian scaling limit, and finite-depth decoder locality obstruction.
- Strict finite-dimensional full-strip thermal derivative inequality and impossibility of an exact exponential interval for nonconstant finite-dimensional correlators of the stated type.
- Exact commuting exponential-interaction l-bit squared commutator and two-sided time-averaged logarithmic front; volume-uniform compact-time perturbation control for the specified noncommuting perturbations.

## Executed R03 verification
Local Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. No external solver or new GitHub job necessary for these analytic and elementary arithmetic checks. `code/r03_verify.py` generated data/r03_results.json and associated raw outputs/figures. Exact rational GUE coefficients at N=1,...,24; 7 brickwork layers, 21,837 nonzero support states summed across layers, exact endpoint distribution and normalization. Floating-point Hermite quadrature: 35 cases, max element discrepancy 1.281e-14, max connected SFF discrepancy 1.546e-13. Sine-window tests: 5 windows, 81 times each. Exceptional-state checks N=4,6,8,10; exact integer trace-square identity and sector numerical diagnostics. 50 l-bit cases, max absolute discrepancy 2.199e-14. Floating-point discrepancies are not rigorous error certificates. The mathematical proofs are not replaced by these tests.

Historical external runs: Deepnote R01 ED and barrier records; earlier CVXPY failure preserved. GitHub R02 public reference workflow only: commit 13f47da664986a283751604b803da55035ed48a6, run 46362628849, job 141661006512, success. No new external run or repository mutation in R03.

## OPEN (not falsely closed)
General deterministic local-Hamiltonian symmetry-resolved RMT universality; strong ETH in a rigorously specified chaotic class; generic deterministic/3D butterfly velocity; physical factorized MSS asymptotic saturation; noncommuting all-time MBL stability; arbitrary resource-constrained recovery synthesis; hardware validation and bibliographic priority. Unrestricted strong ETH is disproved, not proved by changing its definition. No empirical results or proof-assistant formalization claimed.

## Build audit
latexmk PDF build successful; A4 portrait, 34 pages; final log has no overfull boxes or undefined references. All pages rendered; corrected closure-ledger captions held with their tables. Numerical table values are archived outputs, not fitted claims. SHA-256 manifest covers all delivered files except the manifest itself.
