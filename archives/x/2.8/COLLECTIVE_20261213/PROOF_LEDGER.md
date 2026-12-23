# Collective localization audit — 2026-12-13 (KST)

**General Quantum PCP: NOT CLOSED.** This is one focused audit and proof note, not a numbered R-version or a claim of complete historical reproof.

## Closed results and scopes
- Greatest exact-complete local effect for any nonzero accepting projector: complement of the support of its reduced operator.
- Disjoint tensor-product contexts: every normalized mixture of contextwise exact-complete positive k-local tests has energy at most k times the maximum source-term expectation on a common source trial state. This includes arbitrary reweighting and support choices.
- Unary-clock endpoint-zero minimax: exact optimum 1/(2 S_T), with triangular clock amplitudes and S_T=T(T^2+2)/12 (even) or T(T^2-1)/12 (odd).
- Explicit 8-layer padded verifier with clean-input rejection 16/25: polynomial-copy product amplification with constant lower energy 1/256; optional fixed tensor-OR repetition raises the bound to 3/4. Raw collective-localization optimum Theta(T^-3) for fixed k>=5. The full amplified matrix is not numerically instantiated.
- Approximate completeness: bound (sqrt(xi/mu_S)+sqrt(k u))^2; finite fixed source-projector types supply positive mu_0^k. Requires contextwise uniform approximation, not merely a single YES witness.
- Encoded variant: depth-d two-qubit circuit with input-independent pure ancillas requires d>=log2(2 S_T b'/k) for constant output energy b'>0, under the same contextwise completeness contract. Arbitrary deep encodings and alternative reductions are not ruled out.

## Validation and limitations
Exact finite arithmetic: 1,116 physical-clock term checks, 999 normalization identities, 45 support factorizations, 80 partial projection inclusions, 289 scalar robust-completeness checks, 39 rank-one certificates. Floating cross-checks: 45 local-operator and 20 dense-spectrum cases. See collective_checks.json and verification.log. General proof rests on the analytic arguments, not finite tests.

The December 2 baseline archive is preserved member-for-member; historical manuscript proofs are not re-proved. The October 4 BNZ result concerns combinatorial soundness and a growing alphabet, not the needed constant-locality normalized spectral promise. No external solver or GitHub execution/upload. Standard Python/NumPy suffices for the stated finite checks.

## Remaining exact obligation
Construct a uniform polynomial-time fixed-physical-qubit-local constant-relative-ground-energy-gap reduction for arbitrary QMA inputs outside the ruled-out raw contextwise localization strategy. No new assumptions are counted as completed theorems. No positive lower bound for the unrestricted conjecture is proved.
