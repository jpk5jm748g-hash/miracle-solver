# R23 audit — 2026-12-13 KST

## Parent and preservation
- R22 ZIP SHA-256: `821c2d2e4bba2725417bd5aa7c29c0c9ef6a264ac6e775e7e2bab2ed93862e10`; all 285 manifest entries checked successfully. Parent PDF in verified archive used as authority.
- Parent archive PDF and separate standalone PDF differ in binary hash (recorded in `results/pdf_integrity_r23.json`), but all 170 extracted page texts and 0.4x RGB renderings agree. New authority preserves all 170 parent pages and all seven supplement pages, tested for text and 0.4x raster equality; all 177 are A4.
- Existing source, code, data, prior external-run records and historical manifest retained. Old README/STATUS preserved with R22 suffix; old authority replaced by page-preserving merged authority. No nested parent ZIP. No new external solver; no Deepnote. No external upload. PDF compiled twice and all seven new pages visually inspected. Final log has no overfull or unresolved-reference warnings. Initial compile failure (missing xcolor) corrected; no failed numerical regression in this turn.

## New proof ledger
| Obligation | Status |
|---|---|
| Charge-resolved normalizations, orthogonal allocations | rederived |
| Conditional unbiasedness and recursive second-moment bound | proved; fixed good tables, independent children, no clipping |
| Global path overflow cap | proved via union bound; failure coupling, not exact unbiasedness after abort |
| Bottom-up tables, median relative counting and positive occupation sampling | proved in ideal arithmetic |
| Improved canonical bound | exp(O(beta t N^(2/3)+log^2 N)) times polynomial factors |
| R18 coupling remainder integrated law | proved at same bound; no end-to-end execution |
| Grand-canonical hierarchical cut-budget corollary | polynomial for O(log N) branch budget, not uniform fixed hopping |
| Balanced cubic torus cut lower bound | proved for directed-hop coefficient sum; not an algorithmic lower bound |
| Unconditioned Poisson dimer second moment | exact exponential proposal-specific example |
| Symmetric Trotter interface | O(M^-2) log Z and O(M^-1) occupation TV, tau L <= 1/8 |
| General original joint HS positivity | false for R22 exact rational witness family |
| General polynomial-time solution and finite-bit production implementation | NOT CLOSED |

## Execution
`code/verify_r23.py` uses Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, seed 20261213. It imports the earlier independent CAR constructor. Four-site strong repulsive complex-hopping ring, fixed approximate tables with log error below .09: 96 batches, 32,912 internal paths, fixed child h=2 and root h=4,12,32. MSE .20871415,.06992188,.02356712; mean occupation TV .19515978,.10146306,.07333058. Maximum allocation squared sum 1.08646544; tree pair contraction error 6.33e-15. These are deliberately small budgets, not production certified recursive budgets. Two-site separate numerical replica generator yields second moment 1.1584645869 vs cap 20.668043647; root h=331, 32 batches, 10,592 paths; predicted MSE .00047874498, empirical .00036910225. Max observed RMS .039955 vs prescribed RMS .25. Four Strang tests passed. R22 sign regression rerun exactly using Fraction; weight -1192326775247888571592110624399/720575940379279360000. No numerical result is an interval or formal certificate. No full bottom-up production-table run, full Gibbs sampler at scale, general bit-complexity implementation, or independent reproof of the entire historical archive.

The 9 December 2026 preprint arXiv:2612.15446 is related work, not used as a premise. No priority or practical speedup claim. Generic sign-problem hardness is not a hardness reduction for the specific uniform doped Hubbard model.
