# R22 audit — 2026-12-12 KST

## Parent and file integrity
- R21 ZIP: `b579dae4aa98728f5762cf5cebdb2311782f88cae3e8a4eec1872d0642069439`; CRC and all 273 SHA-256 entries verified.
- Archived authority PDF: `ab9e20ba3f0902300174b760de9bafb355d85b9ffb52741ef97f6db629fff079`.
- Separately supplied PDF: `ec1445ba79cb217a9a2b6b03cd3b915e782f270da341569087e2813df454e1df`. The bytes differ, but all 163 extracted page texts and 0.4x RGB raster images agree. Use the checked archive PDF as parent.
- 170-page merged authority preserves the text and 0.4x raster of each source page. Seven new A4 pages compiled and rendered. New page text blocks within page bounds. Final compile log contains no undefined references or overfull warnings.
- Existing research source, numerical data, historical external solver records preserved; no duplicate parent ZIP or parent authority PDF. Historical 273 manifest saved under results. No full independent re-proof of historical theorems.

## New claims and limits
| Claim | Status |
|---|---|
| Longest-side split: B_C <= 8 beta t n^(2/3) | proved |
| Charge-resolved rectangular half-amplitude Schatten normalization | proved |
| Allocation squared-weight sum <= 1; intermediate charges allowed | proved |
| Approximate-normalization tables and recursive RMS bound | proved in ideal arithmetic |
| Pair contraction of recursive trees and pinned sampling | proved in ideal arithmetic |
| General fixed density relative counting and positive boundary/occupation sampling | improved subexponential arithmetic bound exp(O(N^(2/3) log N)) at fixed physical parameters and precision |
| Positive two-variable coupling-remainder sampler | same bound, analytical only |
| Ordinary symmetric kinetic-interaction Trotter interface | large-M partition and occupation error bound, not full finite-M HS sampling |
| Original doped HS universal nonnegativity | exact counterexample, not all alternative representations |
| Unrestricted polynomial-time counting, pointwise relative inner weight oracle, original joint HS sampling | not closed |

## Actual execution (not a formal or interval proof certificate)
- Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0; single-thread BLAS, seed 20261212.
- 4-site ring, sector (2,1), beta=.82, U=(8,6,9,7), |t|=.12; Z=292.352004238568. Forced rectangular charge path: 4 allocations; Frobenius difference 4.676275374219725e-16. Max squared allocation sum 1.0000000000000004. 3,760 sampled internal paths; norm contraction error 1.9984014443252818e-15. Pinned output probability error 1.249000902703301e-16. Twelve draws reuse a single tree; not unconditional independent Gibbs samples.
- 24 small-budget root batches, with exact small-instance partition tables. Mean occupation TV .22516349, .12550863, .07690192 at budgets 2,4,6. HS error is not monotone and Z estimates are noisy. The nine-sector two-site table test with budget 48 has max relative error .30280933; it fails the desired constant-accuracy table target. No claim of successful certified-budget run. Actual code is a local regression of the factorization, contraction, and sample mechanism; it is not the full certified finite-bit algorithm.
- Geometry-only regression over 1490 nodes (four tori); not a three-dimensional QMC dynamics benchmark.
- Exact rational negative determinant product at z=2, a=1/10, M=4 checked with Fraction and 24-term Leibniz formula. No external solver needed. New theorem does not depend on the older external FPRAS claims.
- All computations local ordinary numerical/rational arithmetic. No Deepnote and no new GitHub run; earlier GitHub records retained. No new publication/upload. No physical circuit/device necessary for this computational algorithm.
- Finite-bit implementation is described as a precision route; not implemented or formally certified. Main complexity claim is arithmetic resource bound, not FPRAS. General uniform doped Hubbard complexity remains unresolved; generic hardness is not a proof of hardness of that family.
