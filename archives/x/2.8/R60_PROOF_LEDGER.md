# Quantum PCP R60 — local proof-verification ledger

**Date (KST):** 2026-11-21  
**Author:** Han Jae Jun, Chungnam National University  
**Source:** R59 cumulative authority + R60_ADDITION.tex.  
**Research objective:** universal QMA-hard fixed-locality constant relative gap, not claimed in this revision.

## R60-A. Standard amplified QMA verifier interface — CLOSED (known theorem)

Input is a uniformly specified QMA verifier of T>=2 one-/two-qubit gates on w witness qubits plus a clean a-qubit ancillary register, including one output flag. Completeness rejection <=1/100 for at least one witness; soundness rejection >=1/2 for every witness. These fixed numbers are obtained from the established Marriott–Watrous QMA amplification theorem; not an unproved premise or a new contribution.

## R60-B. Explicit unary-clock positive projector list — CLOSED

Clock T physical qubits with legal unary states |1^t 0^(T-t)> for t=0..T. Positive clock penalties: T-1 forbidden-01 projectors; propagation: T positive orthogonal projectors each on <=3 clock plus <=2 work qubits; initialization: a positive 2-local projectors; output: 1 positive 2-local projector. The legal and illegal clock sectors reduce all terms. For J=16(a+1)^2(T+1)^3, H=J(Hclock+Hprop)+Hin+Hout is a sum of exactly M=J(2T-1)+a+1 explicitly listed positive contractions, each at most 5-local.

## R60-C. Full-physical-space ground-energy bounds — CLOSED

Under the NO verifier promise, the compression of Hin+Hout to the uniform legal history kernel is >=1/[8(T+1)] times the history projector, by the exact Q/P ancilla decomposition and output rejection >=1/2. Legal propagation path spectral gap gamma>=2/(T+1)^2. With b=a+1, v=1/[8(T+1)], and J=16b^2(T+1)^3, the two-block quadratic form has both diagonal lower bounds >=v/2, giving H>=I/[16(T+1)] on **all legal states**; on illegal clocks H>=JI. This is unrestricted operator soundness, not code-space-only soundness.

YES valid uniform history state costs <=1/[100(T+1)]. Thus normalized positive 5-local promises:

- YES lambda_min(H/M) <= 1/[100(T+1)M].
- NO lambda_min(H/M) >= 1/[16(T+1)M].
- Difference at least 21/[400(T+1)M], positive inverse-polynomial.
- Strictly positive-baseline tests 1/8 I + (1/2)e_j have normalized gap 21/[800(T+1)M].

This uniform compiler is the standard inverse-polynomial-gap FK/QMA reduction, with full normalization made explicit. It is NOT the R43 universal constant-QG-3/QG-4 decoder compiler.

## R60-D. Exact Dirichlet sine-clock Rayleigh upper bound — CLOSED

For every verifier and T>=2, use legal history amplitudes sin(pi t/T) (t=1,...,T-1) with endpoints zero. Input/output costs vanish; the propagation Rayleigh quotient is exactly 1-cos(pi/T). Consequently lambda_min(H/M) <= J[1-cos(pi/T)]/[J(2T-1)+a+1] <= pi^2/[2 T^2(2T-1)]. This shows the exact dilution in the **specific direct unary-clock architecture**; it is not a universal impossibility theorem for Quantum PCP.

## R60-E. Rational precision handoff — CLOSED under standard explicit gate encoding

Each at-most-five-local gate projector has dimension <=32. Approximate its matrix in rational operator norm <= eta, with eta=1/[10000(T+1)M]. Set d=(C+eta I)/(1+2eta). Then 0<=d<=I, ||d-e||<=2eta; the normalized Hamiltonian shifts by <=2eta in operator norm. Both thresholds remain separated. Polynomial-time bit complexity assumes the conventional finite universal gate set with uniformly computable algebraic matrix entries.

## R60-F. Exact-size noncommuting finite implementation — VERIFIED

w=1, a=2, T=2; U1=Hadamard(scratch), U2=CNOT(scratch->output). Every clean witness has rejection exactly 1/2, meeting the NO promise. Physical register: 5 qubits, dimension 32; J=3888, M=11667. Noncommuting U1/U2 and propagation projectors independently checked. Numerical eigenvalue of actual NO full 32x32 matrix is 0.09758740616958919 >= analytic 1/48; YES comparator U1=X(scratch), U2=CNOT gives zero-energy history and full-matrix ground energy zero. Sine history trial has energy J. 49 Dirichlet path sizes T=2..50 checked against analytical eigenvalues. Numeric checks are supporting finite tests, not the proof for all T.

## Geometric assignment and scope

All registers can be indexed on a finite periodic T^3 lattice or solid-torus subdomain, and any explicitly specified Möbius Z2 qubit permutation conjugates the Hamiltonian without changing its spectrum or 5-locality. No geometric nearest-neighbor requirement is proved. R59 local Gaussian-effect approximation is compatible with the explicit inverse-polynomial perturbation budget, but not essential to the FK proof or a source of constant-gap amplification.

## Final status

- Positive at-most-five-local QMA compiler and inverse-polynomial normalized promise: **CLOSED**.
- All-physical-state NO soundness, rational precision interface, exact sine-clock trial: **CLOSED**.
- Uniform constant relative-gap fixed-locality QMA-hardness for arbitrary sources: **NOT CLOSED**.
- General Quantum PCP and R43 universal QG-3/QG-4 all-state decoder compiler: **NOT CLOSED**.

## Prior mathematical sources

Kitaev--Shen--Vyalyi, *Classical and Quantum Computation* (2002); Marriott--Watrous, *Quantum Arthur--Merlin games* (2005); Aharonov--Arad--Vidick, *The Quantum PCP Conjecture* (2013). This R60 article is a quantitative interface/verification, not a claim of original discovery of the Feynman--Kitaev construction.
