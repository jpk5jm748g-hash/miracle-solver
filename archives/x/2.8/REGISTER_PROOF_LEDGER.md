# Register consistency addendum — 27 November 2026 KST

## Source and scope
- Reopened the 26 November exact-transfer LaTeX and proof ledger, the R62 remaining-audit file and prior 134-member ZIP. The supplied local representation of the amplified effect remains an unproved universal premise.
- The published streaming QPCP result (Bergamaschi--Metger--Vidick--Zhang, CCC 2026, Definition 1.9 and Theorem 1.4) provides polynomially described amplified effects; it does not establish fixed qubit locality. BNZ's October 2026 combinatorial amplification is distinct from energy-gap amplification. No new public priority claim is made.
- This pass tests the register-consistency and direct-flag routes rather than making another numbered clock/rounding revision. The user requested a general closure; it was not achieved.

## CLOSED on stated models (analytic proofs in the 7-page English addendum)
1. Any pure or mixed physical state of m witness registers: edge square-root marginal inequality ||sqrt(rho_i)-sqrt(rho_j)||_HS^2 <= 8 e_ij(1-e_ij). Proof via polar decomposition and Schatten Holder; no assumption of commuting marginals.
2. Connected regular graph: f <= u+sqrt(8e/gamma), and U+2B/(gamma*tau) >= D*(F)-tau I. All-state proof. NO K_reg >= gamma b^2 I/16; YES <= a/2. Complete graph yields a polynomial list and gamma>=1. Source YES error must be sufficiently small (not just 1/4 for every b). Weighted complete-pair variant NO >= b^2/8. The YES product-copy witness is existential, not a cloning isometry or exact QG recovery.
3. Streaming OR of commuting local projections: fixed (k+1)-qubit-local positive flag list g_jl, all-state K_clip >= F/L, YES <= source minimum. Exact sector minimization for single context. This loses 1/L in energy density and does not amplify the gap.
4. Whole-register SWAP sign = parity of coordinate signs. Honest copies of a Bell-pair state incur 1/4 average single-coordinate swap rejection, whereas global rejection is zero. Direct approximation of global swap rejection by terms touching <n physical qubits has optimal operator-norm error 1/2; no restriction on commutation of those terms. This is an unencoded model, not a general impossibility result.
5. Two rank-one projection common-record optimum in dimension two is (c+s-1)/(2 sqrt(2)). Explicit attaining POVM and coherent isometry. Overlapping swaps on three qubits yield (sqrt(3)-1)/(4 sqrt(2)) > 1/64. Direct sum attains it on the entire space. This is an obstruction to common classical records of these two factors, not to every possible local encoding or to the total Hamiltonian.
6. Torus normalized Fourier gap and heat-kernel spectral transformation explicitly identified; no claim that relabeling or smoothing ensures physical locality. Z2 swap parity is exact; solid-torus labeling supplies no independent gap.

## NOT CLOSED
- A uniform fixed-qubit-local, positive, polynomial-size implementation of the streaming rejection effects and quantum consistency checks with constant normalized YES/NO separation for arbitrary QMA inputs. The register-level construction has growing register dimension; the fixed-qubit construction has a shrinking lower bound. The standard QPCP conjecture and general simultaneous QG-2/3/4 remain NOT CLOSED.
- The two proposed routes were not connected into a solution. No assumption of exact cloning, common eigenbasis, simultaneous local swap records, or uncounted penalty weights is allowed. The all-state estimates and finite numerical results are not an assertion of general QPCP impossibility.

## Checks and provenance
- Local Python/SymPy exact arithmetic, no external solver. 1,500 rational statewise inequalities; 5 source, 5 full-register and 5 linear-decoder PSD certificates; 4 OR orders, 4 flag sectors, 1 upper bound, 77 single-context cases, 56 parity marginal equalities, 2 Bell swap checks, 4 exact POVM PSD checks, 2 symbolic error squares. Numerical eigenspectra are illustrative.
- Prior archive payloads retained. The presentation baseline is reconstructed from the three PDFs in the 26 November ZIP. All 292 pages match the mounted prior cumulative PDF in text and in raster at scale 0.65. Historical R62 proofs are not independently re-proved or recompiled in this pass. New addendum compiled separately; see reproduction audit.
