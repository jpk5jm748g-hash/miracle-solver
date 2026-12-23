# QPCP R55 — cumulative proof and interface ledger

**Date:** 2026-11-17 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Inherited cumulative authority:** R54; original R10 70 pages retained; R46–R54 source additions and proof ledgers retained.

## R55.1 — Noncommutative bounded-effect sampling — CLOSED

Let `D=2^N`, let `A_i` be Hermitian positive contractions on a `D`-dimensional Hilbert space, and let `K = sum p_i A_i`. There is an equal-weight list of `M` effects approximating `K` in operator norm to error `eps`, provided `M >= ln(4D)/(2 eps^2)`.

**Local proof:** `exp(theta x) <= 1-x+x exp(theta)` on `[0,1]`; functional calculus; monotonicity of `log`; scalar Bernoulli Hoeffding lemma with `theta^2/8`; Lieb/Tropp independent-matrix Laplace inequality with deterministic shift; two-sided Laplace tail `2D exp(-2 M eps^2)`; strictly positive probability of success. This proof uses the stronger `[0,I]` interval and not just the generic centered-matrix Hoeffding bound. Full proof is in `R55_ADDITION.tex`.

## R55.2 — Positive R54 coupled margin implies polynomial-length equal-weight checks — CLOSED

Input certificate: `K in C_E`, `K-C_F >= delta I`, `V^* K V <= U_F`, `0<delta<=1/16`, with `C_F=3I/32 + D^*(F)/2`, `U_F=5I/32+F/2`. The optimizer is a local convex combination; *finding* it is not asserted.

Take `eps=delta/16`, `eta=2 delta/5`,
`M=ceil(128 (N+3) ln 2 / delta^2)`, and select `A_{i_j}` by R55.1. Set `g_j=(1-eta) A_{i_j}` and `K_M=M^{-1}sum g_j`. Exact inequalities:

- `K_M-C_F >= (delta-eta-eps) I = 43 delta I /80` on the **entire** physical Hilbert space.
- `V^* K_M V <= (1-eta) U_F+eps I <= U_F`, because `U_F >=5I/32` and `eta*5/32=eps`.
- Every output effect satisfies `0 <= g_j <= I` on an original allowed support of size `<=k`.
- For fixed `delta`, `M=O(N)`; for inverse-polynomial `delta`, length `M=poly(N, delta^{-1})`.

**No completeness slack is assumed in input.** No commutativity or product-state assumption is made. This proves *existence and list length* only, not a polynomial-time algorithm to solve the exponentially dimensional source SDP. Without a rational/succinct supplied mixture, bit complexity of output coefficients is not uniformly bounded by this theorem.

## R55.3 — Coupled SDP positivity iff a positive finite-list margin exists — CLOSED

For each fixed finite-dimensional instance, `t_* > 0` iff some equal-weight admissible positive local list satisfies QG-4 with strict positive QG-3 margin. The direction from the convex R54 optimizer to a list is R55.2; converse is inclusion in its compact convex set.

## R55.4 — Completeness-overshoot repair — CLOSED

For an explicitly certified operator overshoot `V^* K V <= U_F + kappa I`, with `K-C_F >= delta I`, define `alpha = kappa/(5/32+kappa)` and `K'=(1-alpha) K`. Then `V^*K'V<=U_F` and `K'-C_F >= (delta-alpha)I`. If `delta>alpha`, R55.2 applies to `delta'=min(delta-alpha,1/16)`.

## R55.5 — Geometry and noncommutativity — CLOSED within stated scope

The local-test support list is preserved exactly. Under explicit physical-site permutation, including a valid `T^3` relabeling, solid-torus cell-incidence identification, or Möbius seam permutation, the certified bounds are unitarily covariant. This is not a nearest-neighbor construction unless the incoming support hypergraph was already nearest-neighbor. `F` may be a Gaussian or Chebyshev positive contraction *only if* its positivity and the coupled margin have been established independently.

## Exact unresolved interface — NOT CLOSED

The general QMA-hard constant-relative-gap Quantum PCP proof requires a *uniform deterministic polynomial-time* reduction from **every succinct QMA verifier** to polynomially many fixed-locality checks with constant YES/NO normalized spectral separation. R55 does not construct the positive-margin R54 SDP solution or certify such a uniform margin for arbitrary instances. Even when R55.2 creates polynomially *many* terms, naive search over the finite ensemble is exponential in the physical number of qubits and the R54 full-space SDP matrices have dimension `2^N`.

## Independent reproduction checks

- `python verify_r55.py` checks the exact `43/80` algebra, bounded-effect scalar mgf step, one-, two- and three-qubit noncommuting encoded examples with finite equal-weight lists of 90,853, 113,566 and 136,279 terms, and the operator-order completeness overshoot repair.
- Computations corroborate specific finite witnesses; the R55.1–R55.4 proofs hold for all finite `N` by the written matrix inequalities.
- Tropp, *Foundations of Computational Mathematics* 12 (2012), 389–434, DOI 10.1007/s10208-011-9099-z, is cited for the matrix Laplace method.

## Status table

| Interface | Status |
|---|---|
| Matrix bounded-effect equal-weight approximation | CLOSED |
| R54 positive full-state margin -> equal-weight positive local term list | CLOSED |
| Original QG-4 completeness even when saturated | CLOSED |
| Certified numerical completeness-overshoot repair | CLOSED |
| Specified 4-tool locality relabeling covariance | CLOSED |
| Uniform deterministic polytime discovery for all QMA-hard inputs | NOT CLOSED |
| General Quantum PCP conjecture | NOT CLOSED |
