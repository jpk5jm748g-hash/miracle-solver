# V13 — cumulative scoped-proof ledger
Date: 2026-12-01 KST  
Author: Han Jae Jun, Chungnam National University  
Scope: theory and synthetic computation; no experimental measurements.

## Provenance and verification
The supplied V12 ZIP was extracted and all 91 manifest entries matched before editing. The 69 inherited scoped entries, historical ledgers, sources, figures and numerical files were retained; the inherited proofs have not all been independently re-audited. The V12 ledger is preserved verbatim as `V12_STATUS_HISTORY.md`. The main source and PDF have been updated rather than replacing the historical theory with a shorter surrogate. This edition uses local Python 3.13.5, SymPy 1.14.0, NumPy 2.3.5 and SciPy; no external GitHub solver or experimental data. The V12 exact certificate was rerun successfully. No wholesale rerun of other historical codes.

## New entries (70–76, Section 27)
| ID | Result | Scoped status |
|---|---|---|
| 70 | Stationary macroscopic mode selection in specified finite-mode depleted Lindblad counting sector; exact harmonic identity; g2 -> 1 | CLOSED in that diagonal count model at unique minimum threshold and large occupation. Not spatial interacting quantum condensation or full quantum stationary uniqueness. |
| 71 | Exact nonlinear phase-chart cancellation and sharper initial attraction radius | CLOSED in unchanged V3/V7 model and norm; 7/65000 <= r_ns <= 1. Sharp equality OPEN. |
| 72 | Continuous longitudinal dispersion stability at all real nonzero k | CLOSED at V3 coefficients, rational Bernstein positivity for x=k^2 in (0,36], analytic tail; no gap uniform down to k=0. |
| 73 | Unprojected nonlinear deterministic weak-amplitude diffusive limit | CLOSED on fixed slow times for delta=epsilon^3, specified smooth Wiener datum. Not full-amplitude nonlinear stochastic KPZ. |
| 74 | Quantitative critical continuum extinction S(t)=O(1/t) | CLOSED for V12 global sufficiently regular scalar solutions with bounded initial reservoir; no bound on real detuning amplitude. Above-threshold converse OPEN. |
| 75 | Regularized stationary observable for actual finite-ring winding flux | CLOSED given V12 persistent finite-ring stationary density and rank hypotheses. Error O(delta+a); constant not evaluated, no numerical stationary rate or ergodicity. |
| 76 | Material-parameter-dependent projected acoustic form factor | CLOSED in specified factorized low-density exciton model and isolated-frequency acoustic bath. Actual material overlaps, driven bath and cutoff-uniform reduction OPEN. |

## Reproduction and diagnostics
- `verify_v13.py`: exact characteristic determinant, exact Machin enclosure of pi, six Hurwitz determinants with rational coefficient lower bounds and positive Bernstein coefficients on the single interval [0,36], analytic high-k bound, exact diffusion coefficient and two-mode entropy algebra. No eigenvalue sampling as proof. The attempted broader Q enclosure was too conservative; narrowed exact Machin-certified Q interval used, with no physical coefficient change. The script also ran 9 finite-time synthetic Gillespie trajectories across K=40,160,640; 2,344,005 events total. Burn-in 50 and averaging time 100 per path; no certified mixing time or stationary sampling error bound. The diagonal stationary count limit is separately proved analytically.
- `verify_v13_local.py`: exact rational chart bound and symbolic cancellation; 8 deterministic exponential time differencing runs for weak modulation (two grid/time resolutions per epsilon). Largest absolute difference of refined RMS phase errors <5.6e-10, not a continuum discretization error certificate. The full Wiener-space limit is separately proved analytically.
- `verify_v12.py`: reran the inherited exact integer/rational certificate and checked successful exit.
- Results are in `results/v13_verification.json` and `results/v13_local_checks.json`. No formal proof-assistant execution. The continuous-wave-number result concerns the engineered momentum filter with V3 parameters, not an arbitrary device.
- 101 A4 pages, 30 inherited figures, two new tables; final TeX compiled twice, new pages 89–95 and neighboring pages rendered and inspected. One initial new overfull line was corrected; final log has no overfull or undefined-reference warnings. Inherited amsmath warning remains. The cumulative document now exceeds the preferred 100-page target; no historical material was removed to force a page limit.

## Residual theoretical interfaces (excluding measurements)
1. General above-threshold continuum nonvacuum invariant law and uniqueness under unclipped spatial noise; numeric stationary finite-ring rate and continuum crossing law. Critical decay and angular rate regularization do not establish these.
2. Sharp basin radius equality; the new lower bound is 7/65000, upper bound one.
3. Actual driven semiconductor reservoir and band reduction, cutoff-uniform microscopic limit, spatial interacting macroscopic condensation at fixed density/thermodynamic scaling. The stationary large-occupation finite-mode theorem is not this stronger result.
4. Finite-amplitude full stochastic original complex-field continuum phase reduction, removal of noise regularization, defects and thermodynamic dynamic universality. Weak-amplitude unprojected deterministic limit and continuous spectral stability are not a nonlinear KPZ theorem.

Overall: 76 cumulative scoped entries (69 inherited + 7 new), not 76 newly audited proofs. The unrestricted research goal remains OPEN. Byte integrity and local arithmetic are not independent formal certification of all analytic arguments.
