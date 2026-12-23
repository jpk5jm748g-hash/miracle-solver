# Quantum PCP R62 — exact local proof-verification ledger

**Date (KST):** 2026-11-24  
**Author:** Han Jae Jun, Chungnam National University  
**Baseline:** R61 cumulative English LaTeX and original R60/R61 FK term definitions, not secondary summaries.

## R62-A. Two-projector rejection angle — CLOSED

Let P project onto the correct all-zero ancilla subspace, Q=I-P, and R be the full-work Heisenberg reject projector, all as in R60. For a NO verifier of rejection at least r on every clean-input witness, PRP >= rP. The projection identity ||P(I-R)||^2=||P(I-R)P|| <=1-r and the exact two-projector norm inequality give Q+R >= (1-sqrt(1-r))I. For r >= 1/2, the rational lower bound Q+R >= I/4 is unconditional. No commuting assumption.

## R62-B. Vector-valued discrete endpoint coercivity — CLOSED

For arbitrary x_0,...,x_T and projectors Q,R with Q+R >= kappa I, the exact sum of squared endpoint distances satisfies sum_t (||x_t-x_0||^2+||x_t-x_T||^2) <= T(T+1) sum_{t=1}^T ||x_t-x_{t-1}||^2. Combining with endpoint projection coercivity yields

E = 1/2 sum ||x_t-x_{t-1}||^2 + ||Qx_0||^2 + ||Rx_T||^2 >= kappa/[4T(T+1)] sum ||x_t||^2.

This holds for all work vectors, not only zero-propagation history vectors.

## R62-C. Physical unary-clock all-state handoff — CLOSED

R60 physical clock/legal-space and gate-unwinding terms are unchanged. The actual local initialization operator is the sum of a individual one-qubit excited-ancilla projectors at clock time zero; this sum is >= the global analysis-only projector Q. The final clock-time penalty is the projector R after unwinding. Thus full legal-space H_1 >= I/[16T(T+1)]. Every illegal clock block is invariant and carries clock penalty >=I. Hence the same bound holds on the full physical Hilbert space for all states. The number of distinct positive 5-local projector summands is **M=2T+a**.

## R62-D. QMA completeness, NO threshold, amplification — CLOSED

A clean-input YES history has energy q_yes/(T+1). Strong standard QMA amplification is uniformly selected by a gate-count-only doubling schedule so q_yes <=1/(32T) and every NO witness is rejected with probability >=1/2. The resulting normalized promise is YES <=1/[32T(T+1)(2T+a)] and NO >=1/[16T(T+1)(2T+a)], separation Delta_62=1/[32T(T+1)(2T+a)]. For T=2, a=2, the new guaranteed normalized NO lower 1/576 improves R61 1/3888 by a factor 27/4. The new YES error tolerance is 1/64 rather than R61's 1/432.

## R62-E. Sharp-order scalar-clock comparison — CLOSED

The exact sine-clock test vector, supported only on legal times 1,...,T-1, has both endpoint penalties zero and Rayleigh energy 1-cos(pi/T) <=pi^2/(2T^2) with one-copy propagation. Combined with the R62 full-space lower bound, this proves unnormalized NO energy of order T^{-2} for this standard unary-clock architecture, with quantitative constants independent of a. The normalized energy scales as [T^2(2T+a)]^{-1}. This result is explicitly architecture-scoped, not a constant-gap no-go theorem for arbitrary quantum PCP.

## R62-F. Uniform support reduction and rational conversion — CLOSED

Unused ancillary qubits, excluding the designated output, are deleted from the verifier circuit. Since at most two new ancillary labels occur per one-/two-qubit gate, a <=2T+1, hence M<=4T+1. R58 affine repair of each polynomial-precision local Hermitian approximation preserves positive 5-local contractions and leaves at least 15 Delta_62 /16 of the rational promise gap. No spectral eigenvalue oracle is used in the construction.

## R62-G. Finite arithmetic and simulation audit — VERIFIED

`verify_r62.py` directly constructs the *literal physical local initialization sum*, all legal and illegal clock words, noncommuting Hadamard/CNOT gates, and YES comparator. Tests include 4 full physical matrices with T=2,3,4,5 and dimensions 32,64,128,256; 5 exact rational LDL positive certificates for noncommuting 2x2 endpoint projection pencils; and 600 random complex-valued path tests. All pass; see `R62_FINITE_CHECKS.json`. These tests support but are not used for the general proof.

### Exact predecessor simulation-handoff correction

`verify_r60.py` and `verify_r61.py` previously replaced the *sum* of two local initialization projectors with the *union* projector Q=I-|00><00| in their 5-qubit numerical matrices, though R60's mathematical Hamiltonian correctly defined the sum. They differ in the doubly excited ancilla sector (2 vs 1), so the old matrices were not literally identical to the advertised term list. R62 rebuilds the exact operator term by term. The corrected NO ground energies coincide with those old reported 5-qubit values to numerical precision, but the mismatch is an actual finite-validation interface issue and is not silently overlooked. The universal R60 and R61 analytical bounds use H_in >= Q and remain valid.

## Final scope

- Endpoint projector, path, physical QMA inverse-polynomial energy and rational local-output theorems: **CLOSED**.
- General QMA-hard, fixed-locality, constant *normalized* spectral-energy gap: **NOT CLOSED** (no uniform constant energy-density amplifier follows from these estimates).
- Original unrestricted Quantum PCP conjecture: **NOT CLOSED**.
- T³, Möbius and solid-torus transformations are label/holonomy covariance of explicitly given Hamiltonians, not a claimed nearest-neighbor geometric simulator.

References for *standard* inputs: Kitaev, Shen and Vyalyi (2002); Marriott and Watrous (2005); Nagaj (2018). The displayed explicit R62 constants are derived, not attributed to those sources as novel conjecture resolutions.
