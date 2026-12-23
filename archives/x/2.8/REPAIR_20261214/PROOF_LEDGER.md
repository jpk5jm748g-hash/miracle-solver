# Encoded repair continuation — 2026-12-14 KST

## Proved within stated domains
- Stabilizer average preserves each local support and code compression. Exact syndrome recovery inequality with penalty lambda >= max_s w(E_s)/c_s; decoder CPTP and exact on code; exact minimum transfer by factor 1/(1+lambda).
- Syndrome-distance soundness implies a sufficient penalty N*max_q incidence(q)/sigma. The claim requires the stated syndrome bound; efficient minimum-weight recovery is not inferred.
- Constant-size block replacement R_j=G_j A_j G_j+I-G_j: full-space operator lower bound via product decoder, exact logical compression and exact minimum; no normalization or term-count increase. Physical locality bounded by block size times number of blocks touched. General noncommuting local effects permitted.
- Worst-case optimal additive flag budget over nontrivial blocks for prescribed supports and weights; replacement avoids this budget.
- If an efficient encoded compression approximates the amplified filter, transfer gives gap (b-a-2epsilon)/(1+lambda), or b-a-2epsilon for block replacement. This is an implication, not a construction of the compression.
- High-distance stabilizer codes with distance greater than test locality compress every local term to a scalar. This is a restriction on static whole-logical-space simulation, not on all promise-preserving reductions.

## Explicit finite verification
36 exact rational PSD tests, 12,288 exact twirl matrix-entry comparisons, full 64-dimensional physical matrices. Source compressed minimum and repaired replacement minimum both exactly 1/12; syndrome penalty minimum 1/44; block additive penalty minimum 1/28. Floating-point cross-checks supplement exact tests. The finite tests are not the proof of the general theorems.

## Remaining obligation — NOT CLOSED
A uniformly polynomial-time fixed-qubit-local representation of a suitable amplified QMA-hard family, with a constant YES/NO promise gap, remains unconstructed. In particular the code-compression hypothesis is not derived for arbitrary QMA inputs. No general Quantum PCP solution or experimental implementation is claimed. No external solver/GitHub execution or upload was performed. The previously frozen 319 pages are preserved; earlier proofs are not independently re-proved here.
