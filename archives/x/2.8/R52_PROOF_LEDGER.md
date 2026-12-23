# Quantum PCP GTSM R52 — Exact Local Proof Ledger

**Author:** Han Jae Jun, Chungnam National University  
**Date:** 2026-11-16 (KST)  
**Cumulative authority:** `QPCP_GTSM_R52_CUMULATIVE_20261116.tex` / `.pdf`  
**Independent finished paper:** `QPCP_R52_MAIN_20261116.tex` / `.pdf`

## R52.1 — General positive local quantum minimax = finite primal LP — CLOSED

Given n qubits, a nonempty explicit hypergraph E of admissible supports (with a check allowed to use a subset of its assigned support), and a **diagonal target**
`F_f = sum_x f(x)|x><x|`, `0<=f(x)<=1`, the infimum of operator-norm error among finite normalized equal-weight positive contractions is exactly the primal LP on `(p_S,u_{S,b},epsilon)`:

`p_S>=0, sum_S p_S=1, 0<=u_{S,b}<=p_S, |sum_S u_{S,x_S}-f(x)|<=epsilon` for all x.

Proof: computational-basis dephasing is a norm-contractive unital local-preserving operation; the diagonal responses are represented by p/u; the converse uses local diagonal contractions and finite rational repetition. For rational f an exact finite optimal list exists. General real f is covered at the **infimum** level; rational repetition may approximate an irrational weight. Arbitrary noncommuting original checks are included in the lower bound.

**Scope:** The LP has 2^n target constraints in general and is not claimed polynomial time for arbitrary succinct f.

## R52.2 — Exact signed-measure dual — CLOSED

For any signed measure mu with total variation at most 1, define the marginal `mu_S(b)=sum_{x:x_S=b}mu(x)` and its positive mass `h_S(mu)=sum_b max(mu_S(b),0)`. Then

`epsilon_E(f)=max_{||mu||_1<=1} {sum_x mu(x)f(x)-max_{S in E}h_S(mu)}`.

Finite compact convex minimax and the explicit support function of local positive contractions give equality, not merely a weak lower bound. Witnesses are valid for **all positive local quantum lists** because dephasing cannot increase operator-norm error.

### OR special case fully recovered

With `t=max_p min_i P_{S~p}(i in S)` and a dual vertex distribution y satisfying `y(S)<=t`, the signed measure

`mu = (1/(2-t)) sum_i y_i delta_{e_i} - ((1-t)/(2-t)) delta_0`

has norm 1, positive marginal mass `t/(2-t)` for every S and objective `(1-t)/(2-t)`. The local OR-projector list attains the same error, recovering R51 by a second independent derivation.

## R52.3 — Parity projector and encoded light cones — CLOSED

For `F_odd=(I-Z_1...Z_n)/2` and any hypergraph consisting entirely of proper supports `S != [n]`, the exact minimax error equals `1/2`, attained by the single allowed zero-local contraction `I/2`. The witness `mu(x)=2^{-n}(-1)^{|x|+1}` has vanishing marginal on every proper subset and objective 1/2.

If U is a depth-d n-qubit unitary circuit of disjoint two-qubit gate layers, a k-local positive list approximating `U F_odd U^dagger` with error **strictly below 1/2** requires `k 2^d >= n`. Under nearest-neighbor cubic T^3 gates, it requires `k(2d+1)^3 >= n`. Neither conclusion covers nonunitary, ancilla-adding general encoders or weaker QG certificates.

## R52.4 — All k-subsets, Hamming symmetry, deterministic exact compiler — CLOSED

The **allowed support hypergraph is exactly all k-subsets** (not merely a superfamily); actual checks may have smaller support. For any Hamming-symmetric diagonal target `f(x)=f_{|x|}`, the entire quantum minimax problem is exactly

`min_{0<=a_j<=1} max_{0<=w<=n} |sum_j C(w,j)C(n-w,k-j)/C(n,k)*a_j - f_w|`.

All `C(n,k)` positive diagonal k-local terms of local count-response `a_j` attain the optimum. For fixed k, this gives deterministic polynomial-time exact rational compilation of rational target values. There is no corresponding polynomial-time promise for arbitrary hypergraph E or unrestricted f(x).

## R52.5 — Sharp one-local Hamming threshold formula — CLOSED

For target `f_s(x)=1_{|x|>=s}` and **exactly the singleton support family**, let `D=max(2s-1,2(n-s)+1)`. Then the optimal quantum positive one-local error is exactly `(D-1)/(2D)` and is attained by n terms:

- if `2s-1<=n`: response `(a0,a1)=(1-n/D,1)`;
- if `2s-1>=n`: response `(a0,a1)=(0,n/D)`.

Both agree at equality. Lower bounds use only `g(s-1)<=eps`, `g(s)>=1-eps`, `g(0)>=0`, `g(n)<=1`. No heuristic approximation enters.

Exact rational three-case tests: `(n,k,s)=(6,2,3)` -> `7/17`, `(7,2,4)` -> `3/7`, and `(8,3,4)` -> `17/42`, with explicitly printed primal responses and elementary dual inequalities in the paper.

## Four-tool interpretation — precise, restricted interface

- **Gaussian:** entire functional calculus maps local projectors through `O_S=(I-exp(-alpha O_S))/(1-exp(-alpha))` with support unchanged.
- **T^3:** periodic support geometry provides a specific E; no all-to-all support assumption is smuggled into a nearest-neighbor physical lattice.
- **Möbius:** Boolean subset Möbius inversion and genuine seam permutations are distinct; a relabeling preserves the minimax value, a changed incidence graph requires a new LP.
- **Solid Torus:** its implemented local check support family is fed explicitly into the primal/dual model.

None of the four geometric structures is assumed to imply the missing QMA-hard constant-density soundness reduction.

## Independent checks and archival integrity

`verify_r52.py` was run independently with the following passed checks:

- 60 primal vs signed-measure dual generic rational-target LP cases, n=2..5;
- 30 genuine noncommuting small-matrix dephasing contractions;
- 1,274 Hamming-threshold parameter pairs with exact Fraction formula vs independent symmetric LP;
- 7 exact signed parity marginal certificates, n=2..8;
- 3 exact rational higher-locality threshold witnesses and exact dual inequalities.

Independent 6-page main paper + full 246-page A4 cumulative PDF compile from the included LaTeX. All 647 prior R51 cumulative root-source labels survive, plus 20 new R52 labels, without duplicates. The last 70 pages of R52 are pixel-identical to the last 70 R51 embedded R10 archive pages at 72 dpi; the original source R10 PDF remains in the archive. Its direct rendering differs slightly from both integrations because `pdfpages` transforms the embedded PDF consistently (this is not a content edit).

## Final endpoint

**CLOSED:** R52.1–R52.5 exactly as scoped above, finite rational implementations, four-tool local support interfaces, and preserved source/code packaging.

**NOT CLOSED:** deterministic polynomial-time reduction from arbitrary QMA-hard verifier inputs to fixed-k positive local terms with a constant normalized YES–NO ground-energy gap and full physical-state soundness. R52 uses diagonal Boolean targets and does not establish quantum PCP.
