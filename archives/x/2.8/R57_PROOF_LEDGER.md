# QPCP R57 — exact local proof-verification ledger

**KST:** 2026-11-19  
**Author:** Han Jae Jun, Chungnam National University  
**Prior authority:** R56 cumulative proof archive and original R10 70-page PDF.

## R57.1 — Loewner-monotone weight flooring: CLOSED

**Premises:** Explicit rational positive local contractions on permitted supports; weights w_a > 0 summing to one, h distinct supports; an arbitrary positive integer M.

Set q_a = floor(M w_a), theta_a = M w_a - q_a and R = sum(theta_a) = M - sum(q_a). The exact identity 0 <= R <= h-1 holds because R is an integer and each theta_a is in [0,1). For K^- = sum(q_a/M) B_a, the operator inequalities

0 <= K-K^- = (1/M) sum_a theta_a B_a <= (R/M) I,

are true on the **entire physical Hilbert space**, with no commutativity assumption. q_a copies of B_a plus R zero local effects give M identically weighted bounded positive checks on original allowed supports.

## R57.2 — Coupled R54 soundness/completeness: CLOSED at certified-input interface

**Additional input conditions:** K-C_F >= delta I, V^* K V <= U_F, delta > 0, F a positive contraction, V an isometry admitting an exact CPTP decoder. As in R54, C_F = 3I/32 + D^*(F)/2 and U_F = 5I/32 + F/2.

Choose M=ceil(16(h-1)/delta) if h>=2, or M=1 if h=1. Then R/M<=delta/16, and

K^- - C_F >= (delta-R/M) I >= 15 delta I/16,
V^* K^- V <= U_F.

This **strictly improves** R56's guaranteed margin 43delta/80 while requiring fewer checks when h>=2; unlike R56 it requires no global coefficient damping. The more general epsilon-budget uses M>=ceil((h-1)/(epsilon delta)) to retain at least (1-epsilon)delta.

**Limit:** The algorithm does NOT find or certify a positive-margin mixture from a succinct general QMA instance.

## R57.3 — Strictly nonzero local tests: CLOSED

The certified output K^- >=(3/32+15delta/16)I is nonzero positive definite. Therefore at least one floor-retained B_a is a nonzero operator. Remove all zero entries, count T nonzero retained terms, and split q_a>0 copies of one nonzero B_a into q_a+(M-T) copies of the contraction [q_a/(q_a+M-T)]B_a. This produces exactly M **nonzero** local positive contractions and leaves the averaged Hamiltonian and support sets unchanged. This is an exact rational construction.

## R57.4 — Exact sharpness of downward-rounding error: CLOSED

On h disjoint one-qubit sites use weights w_a=1/h and B_a=|1><1|_a. For M=th+r with 1<=r<h, all fractional parts are r/h; hence R=r and the common product state |1...1> saturates the operator-norm error ||K-K^-|| = R/M. This establishes sharpness **for the stated monotone construction**, not optimality among all possible compilers.

## R57.5 — Exact conditional QMA spectral promise transfer: CLOSED at supplied-mixture interface

If the source YES filter obeys min(F_YES)<=1/4 and the NO source obeys F_NO>=3I/4, and both cases are supplied mixtures as required above, then E0(K_YES)<=9/32 and E0(K_NO)>=15/32+15delta/16, so the promised separation is at least 3/16+15delta/16. This is a conditional transfer, not a proof that the required mixtures exist for every QMA verifier.

## R57.6 — Numerical/algorithmic checks: VERIFIED (not a replacement for proofs)

- A standalone exact-rational script `r57_compile.py`, using R56's included JSON parser, constructs identical-weight *nonzero* supports and reports rational guarantees. Input local PSD constraints and the source coupled certificate are explicitly marked as mathematical premises, not programmatically certified.
- `verify_r57.py`: **9** noncommuting k=2 full-Hilbert-space matrix scenarios on N=3,4,5; **1,260** exact rational quota tests; **66** exact sharpness-parameter checks. All pass.
- Exact example: N=3, weights 7/19, 12/19; h=2, delta=1/16; M=256, floor counts 94 and 161; R=1. Using a final same-support split instead of zero padding yields 256 nonzero effects with margin >=15/256. No increase in locality.

## Reproducibility

- Integrated A4 cumulative manuscript: **263 pages**; independent R57 English manuscript: **3 pages**.
- R57 proof section: cumulative pages **191–192**; original R10 70 pages reproduced at the end with all **70/70** rendered pages identical to R56.
- **864** inherited distinct LaTeX labels and **15** new labels (total **879**) are unique.
- All files packaged with an internal SHA-256 manifest and an external package checksum; independent ZIP-extracted recompilation and verification are recorded in `R57_REPRODUCTION_AUDIT.txt`.

## Exact final verdict

| Mathematical interface | Status |
|---|---|
| Noncommutative Loewner-monotone floor construction | CLOSED |
| Positive all-state R54 certificate preservation | CLOSED, supplied certified input |
| Encoded QG-4 completeness including saturation | CLOSED, supplied certified input |
| Equal-weight all-nonzero k-local output construction | CLOSED |
| Sharpness of the monotone allocation error | CLOSED |
| Uniform arbitrary-QMA to positive-margin local mixture | NOT CLOSED |
| General QMA-hard constant-gap Quantum PCP | NOT CLOSED |
