# 1 December 2026 KST — final-locality audit addendum

**Unrestricted Quantum PCP: NOT CLOSED.** The frozen 306-page authority of 28 November is retained. No new numbered R-version and no claim of historical reproof are made.

## Closed theorems and scope
1. Signed symplectic overlap: for two nonzero signed Pauli stabilizer projectors, norm of their product is zero under a common opposite sign, otherwise 2^(-r/2), with r the binary commutator rank. This follows by exact compression to the commuting intersection. Zero projectors handled separately.
2. Full-space Gram norm domination gives a rational polynomial-time NO certificate, even for growing active width and arbitrary entanglement between qubits. Not a complete NO decision procedure.
3. Polynomial selected accepting rank: exact orbit bases, phase-sensitive Gaussian-integer Gram entries, rational PSD bisection, and a rigorous interval for the omitted positive tail. No full-space matrix expansion in the compiler. On the specified rank/tail class a scalar positive one-qubit output preserves a constant promise gap. This is a tractable input subclass, not a proof of QMA-hardness or an all-state coherent simulation.
4. Raw-copy consistency boundary: a generalized Shor code yields identical local reductions for an identical-copy state and an antisymmetric state. Every k-local Hermitian sum fails to separate them for n >= (k+1)^2. The exact uniform operator-norm approximation error to the global SWAP penalty is 1/2 in this model. Shallow fixed coordinate changes remain subject to the stated backwards-support bound. Arbitrary deep encodings and alternative reductions are not ruled out.
5. Pairwise certificate is not exhaustive: eight affine-line contexts over GF(8), each realizable using at-most-three-local signed Z Pauli parity factors, have maximum acceptance 2/8 and every pair has overlap one. Thus their rejection minimum is 3/4 despite a zero pairwise rejection bound.

## Actual execution
Python integer and rational arithmetic only for the algorithm, with small NumPy matrix cross-checks. No specialized external solver required; no GitHub action, upload, or external formal verification was performed. The checks are not a substitute for the analytic proofs. Historical proofs have not been independently re-proved. The original Gaussian heat-kernel, torus, and solid-torus labels do not entail the missing energy inequality; Gaussian integer summation is distinct from the original Gaussian filter.

## Remaining exact obligation
Produce a single uniform polynomial-time fixed-qubit-local constant-relative-gap reduction for every arbitrary QMA input. The current general streaming theorem allows long products, not just signed Pauli contexts with polynomial accepting rank. The new method does not establish a complete QMA-hard source subclass or full QG-2/QG-3/QG-4. No constant promise gap for the full problem has been established in this pass.
