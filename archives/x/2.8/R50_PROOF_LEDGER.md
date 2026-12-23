# QPCP GTSM R50 — Exact Local Proof Ledger

**Date:** 2026-11-12 KST  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** `QPCP_GTSM_R50_CUMULATIVE_20261112.tex` / PDF, appended `R50_ADDITION.tex`.

## Statement R50.1 — Universal code-complement lower bound (CLOSED)

For an isometry `V`, `P=VV†`, `Q=I-P`, logical filter `0<=F<=I` with eigenvector `psi` of eigenvalue `a`, and an on-site unitary `U_i` on *each* physical site such that `P U_i P=0`, any normalized positive-contraction k-local list `A=(1/M)sum a_j` satisfies

```
|| A - (V F V† + Q) || >= (1-a)(n-k)/(2n-k),    1<=k<=n.
```

**Exact independent proof:** choose code eigenstate `v=V psi`, escaped states `U_i v` in the complement. For a term with support `S`, at least `n-|S|` escaped states have exactly the same local expectation as `v`; the other expectations are at most one. Average over all sites and all terms, then combine the two operator-norm expectation bounds. No assumptions of commuting terms, bounded per-site degree, product encoded states, or random sampling are used.

## Statement R50.2 — Sharp minimax k-local positive implementation (CLOSED)

For the rank-one product-code projector `Q_n=I-|0^n><0^n|`,

```
inf_{M, 0<=a_j<=I, locality<=k} ||(1/M)sum a_j-Q_n||
= (n-k)/(2n-k).
```

**Explicit achiever:** `n` cyclic windows `S_v={v,...,v+k-1} mod n`, OR projectors `O_v=I-product_{i in S_v}|0><0|_i`, and `a_v=epsilon I+(1-epsilon)O_v`. Each term acts on exactly `k` consecutive sites and is a positive contraction. The vacuum energy is `epsilon`. Each excited bit string hits at least `k` windows, hence its energy is at least `1-epsilon` and at most 1. All-state spectral norm exactly equals `epsilon`.

**Scalar logical filter:** for `G_a=a|0^n><0^n| + Q_n`, the exact optimum is `(1-a)(n-k)/(2n-k)` via `a I+(1-a)A_star`.

**R49 strong-norm handoff:** the stronger sufficient hypothesis `eta<1/16` for this family is attainable if and only if `k>14n/15`. This is **not** a no-go for other, weaker QG certificates.

## Statement R50.3 — Genuine four-tool realization (CLOSED, stated model)

A cyclic core of a solid torus embedded in periodic T³ hosts the `n` cyclic tests. The local OR projector has an exact Boolean Möbius inversion expansion and an exact entire Gaussian spectral-filter identity with parameter `ln 16`; all physical term coefficients are rational. A specified Z2 seam sector can act through on-site change of local frames; the optimal norm is invariant by simultaneous unitary conjugation. The background holonomy is **not** claimed to cause quantum gap amplification.

## Statement R50.4 — Constructive direct full-state QG-3/QG-4 transfer (CLOSED)

For any `F=(1/m)sum f_j` with each `0<=f_j<=I` and k0-local, and any depth-d unitary 2-site gate circuit U, let `V=U` (surjective), `D(rho)=U†rho U`, and `g_j=I/8+U f_j U†/2`. Then `0<=g_j<=5I/8`, support size `<=k0*2^d`, and both **exact all-state** QG residual identities equal `I/32`. No mutual commutativity is assumed. The normalized input promise gap is transported with factor exactly one half, not increased to a constant.

## Scope and exact remaining interface

- This R50 theorem fully solves the defined k-local positive-contraction operator-norm approximation problem for the rank-one complement.
- The R49 operator-norm approximate-complement strategy is strictly stronger than QG-3/QG-4; R50 supplies a positive direct construction without using that strategy when an efficiently generated local filter and bounded-depth unitary encoder are given.
- **NOT CLOSED:** A deterministic polynomial-time uniform compiler that takes *every* QMA-hard source verifier to a bounded-locality positive-term Hamiltonian with a constant normalized YES–NO energy gap and all-state soundness. The condition that the amplified Gaussian filter already admits an efficiently constructible bounded-locality positive decomposition is not derived for general QMA sources.
- **NOT CLOSED:** The standard unconditional Quantum PCP conjecture. No additional quantum-PCP hardness axiom is relabeled as a theorem.

## Independent finite checks

- `verify_r50.py`: complete diagonal spectra for n=1..11 and all k=1..n (66 pairs), exact Fraction arithmetic and analytical equality of achieved norm and lower bound.
- GHZ-like four-qubit two-dimensional code for which each on-site X escapes the code, with a non-diagonal positive logical filter: sample genuine two-local mutually noncommuting Pauli-parity projector list satisfies the universal lower bound.
- SymPy rational noncommuting input projectors transported through a CNOT unitary: exact 4x4 residual matrix equalities `I/32`.
- Boolean Möbius inclusion–exclusion and Gaussian projector filter on all bit strings of window size k=1..4.
- All finite checks corroborate rather than replace the symbolic proofs.

## Manuscript integrity

- Preserves the inherited R10 original 70-page archive inside the cumulative PDF and as byte-identical ZIP member.
- Retains all prior R46–R49 addition sources and verification logs needed to compile or inspect the authority PDF.
- Any existing inherited typesetting warnings are listed in `STATUS_R50.txt`; there are no new unresolved references.
