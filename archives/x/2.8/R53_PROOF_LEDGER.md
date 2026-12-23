# QPCP GTSM R53 — Exact Local Proof Ledger

**Author:** Han Jae Jun, Chungnam National University  
**Date:** 2026-11-16 (KST)  
**Cumulative authority:** `QPCP_GTSM_R53_CUMULATIVE_20261116.tex` / `.pdf`  
**Standalone paper:** `QPCP_R53_MAIN_20261116.tex` / `.pdf`

## R53.1 — General noncommuting positive local minimax = finite SDP — CLOSED

For a finite explicitly given support hypergraph E and **arbitrary Hermitian positive contraction** F on n qubits, optimize the full operator norm of the error of a finite equal-weight average of local positive contractions. The exact *infimum* is the attained finite-dimensional primal SDP:

- p_S >= 0, sum_S p_S = 1;
- 0 <= B_S <= p_S I_S;
- -eps I <= sum_S (B_S tensor I_{S^c}) - F <= eps I.

Finite lists yield such feasible SDP points. Conversely, rational approximations to the weights and repeated local checks approximate any feasible point. The distinction between a minimum of the SDP and an infimum of finite equal-weight lists is explicitly preserved for arbitrary real data. The SDP matrix dimension is 2^n in general; there is no polynomial-time claim for general succinct F.

## R53.2 — Exact Hermitian trace-norm dual — CLOSED

The exact optimum equals

`max_{X=X*, ||X||_1<=1} { Tr(X F) - max_{S in E} Tr[(Tr_{S^c} X)_+] }`.

Proof: compact convex minimax + Schatten infinity/trace-norm duality + the local positive-effects support function `max_{0<=B<=I}Tr(YB)=Tr(Y_+)`. This holds when F and the allowed local terms are non-diagonal and mutually noncommuting. Diagonal pinching of the dual witness recovers R52's signed-measure dual exactly.

## R53.3 — Quantitative local distinguishability — CLOSED

For orthogonal eigenstates rho_+, rho_- of F with eigenvalue difference Delta,

`eps_E(F) >= Delta/2 - 1/2 max_{S in E} D_tr(rho_+^S,rho_-^S)`.

Witness: `X=(rho_+ - rho_-)/2`, exactly trace norm 1, plus traceless reduced positive mass `Tr(X_S)_+=D_tr(rho_+^S,rho_-^S)/2`.

For a positive projector F with eigenvalues 1 and 0 on orthogonal states with identical admissible local reductions, the optimal error is exactly 1/2, attained by `I/2`. In a code of distance d, this holds for distinct codeword eigenstates when all allowed supports have size < d by the Knill-Laflamme condition. This is a direct approximation result, not a QMA-hardness no-go theorem.

## R53.4 — Explicit genuinely noncommuting sharp Pauli family — CLOSED

For n >= 2, P = X_1...X_n, Q = Y_1 X_2...X_n, T=(P+Q)/sqrt(2), F=(I+T)/2. P and Q anticommute, T^2=I, F is a projector, and every proper-subset partial trace of T vanishes. The dual witness X=T/2^n has ||X||_1=1 and Tr(X F)=1/2, while its local positive-mass terms vanish. Hence every proper-support E has exact error 1/2, achieved by I/2.

Independent finite checks: n = 2,...,7, all 246 proper-support witness marginals; exact projector, anticommutator, trace norm and normalized Gaussian filter matrix equalities within stated floating tolerances. Additional 120 independent 2/3-qubit random state-pair/local-effect comparisons satisfy the quantitative trace-distance bound. These finite checks are ancillary to the all-dimension analytic proof.

## R53.5 — Four-tool interface — CLOSED (specified support geometry only)

- Gaussian: normalized entire projector filter `(I-exp(-tau F^2))/(1-exp(-tau))=F`, exactly for F^2=F.
- T^3: its physical couplings define an explicit family E. No all-to-all couplings are assumed for a nearest-neighbor lattice.
- Möbius: an actual register permutation (possibly with tensor-local basis rotations) transports both F and E without changing the optimum. Changing the adjacency pattern requires solving the new SDP.
- Solid Torus: its graph/cell-complex boundary and interior define the allowed physical supports; the dual remains valid.
- Robustness: `|eps_E(F)-eps_E(G)| <= ||F-G||` for Hermitian positive contractions.

## Scope and final statement

**CLOSED:** R53.1–R53.5, as exactly scoped. Theorems are derived from finite-dimensional operator theory and convexity, without new physics axioms or assumptions of Quantum PCP.

**NOT CLOSED:** uniform polynomial-time QMA-hard reduction from every verifier to a fixed-locality positive Hamiltonian with constant normalized ground-energy YES/NO gap and all-state soundness. Strong fixed-target operator-norm approximation is different from this reduction; neither R52 nor R53 solves the latter.

## Reproducibility

- `python verify_r53.py` regenerates `R53_FINITE_CHECKS.json`.
- `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_R53_MAIN_20261116.tex` builds the standalone paper.
- `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_GTSM_R53_CUMULATIVE_20261116.tex` builds the full cumulative paper.
- `sha256sum -c SHA256SUMS_R53.txt` checks the archive member hashes after extraction.

Historical inherited claims R02–R52 are retained as written, not automatically recertified in full by R53's new verifier. R10 original 70-page appendix is preserved unchanged as a file and visually compared against R52's embedded R10 appendix.
