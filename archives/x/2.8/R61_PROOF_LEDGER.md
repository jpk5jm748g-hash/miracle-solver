# Quantum PCP R61 — exact local proof-verification ledger

**Date:** 2026-11-22 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Basis:** R60 cumulative authority, R60_ADDITION.tex, and independently tested full physical unary-clock matrices.

## R61-A. Two orthogonal projectors and principal angle — CLOSED

For orthogonal projections P,R and 0<gamma<=1, P+R <= (1+||PR||)I. From P(I-R)P >= sP, ||PR||<=sqrt(1-s). Therefore gamma(I-P)+(I-R) >= gamma s I/2. No commuting or code-space restriction.

## R61-B. All-clock-sector NO soundness without repeated checks — CLOSED

At legal clock time 0, B=Hin+Hout is the sum of the integer ancilla-excitation operator; at time T it is the final reject projector; at other legal times zero. Thus B>=I-R, B<=b(I-R) for R=ker B and b=a+1. R60 full-history compression PBP>=vP, v=1/[8(T+1)], yields P(I-R)P>=vP/b. The propagation gap gamma_T >=2/(T+1)^2 yields H_J >=min(J gamma_T,1)*v I/(2b). Illegal clock sectors have H_J >= JI and reduce all terms.

## R61-C. One-copy construction — CLOSED

For J=1, M=2T+a, NO lambda_min(H/M)>=1/[8b(T+1)^3M]. Strong QMA amplification, with its final circuit counts T,a, can deterministically meet YES rejection q<=1/[16b(T+1)^2], giving YES upper <=1/[16b(T+1)^3M]. Gap >=1/[16b(T+1)^3M]. Find amplification parameter r by doubling until 2^-r <= 1/[16(a_r+1)(T_r+1)^2]; the final r=O(log(L+2)) since amplification circuit resources are polynomial in L,r.

## R61-D. Balanced-penalty construction — CLOSED

Set J_bal=ceil((T+1)^2/2) and M_bal=J_bal(2T-1)+a+1. With YES rejection <=1/(32b), NO >=1/[16b(T+1)M_bal], YES <=1/[32b(T+1)M_bal], separation >=1/[32b(T+1)M_bal]. Both reductions are standard inverse-polynomial-gap QMA reductions with explicit improved resource counts, not a claim of new QMA-completeness theorem.

## R61-E. Exact arithmetic handoff — CLOSED

Rational local operator norm approximation eta=Delta/64 and affine repair produce positive rational contractions supported on the same <=5 qubits. The normalized promise gap remains >=15 Delta/16. Conventional algebraic finite gate sets enable polynomial bit complexity.

## R61-F. Finite independent tests — VERIFIED (supporting, not global proof)

See R61_FINITE_CHECKS.json and verify_r61.py for full 2^5 physical matrices, unscaled NO energy approximately 0.0340741737109315 for J=1, exact YES zero, J_bal=5, and precise rational thresholds. The finite tests use the physical legal/illegal clock states and noncommuting gates.

## Scope, geometry, novelty, and final status

The two-projector geometric lemma, unary-clock Feynman–Kitaev encoding and Marriott–Watrous strong amplification are standard prior mathematical results. R61's new local deliverable is the explicitly improved normalized physical-energy/resource ledger and the self-consistent amplification schedule, not a novel QMA-completeness claim. T^3, solid-torus and Möbius operations only relabel or conjugate qubit registers; no nearest-neighbor geometric theorem follows. A local Gaussian filter can be used under the already derived rational error budget, but is not a constant-gap amplifier here.

**General fixed-locality constant relative-gap QMA hardness: NOT CLOSED.**  
**General Quantum PCP conjecture: NOT CLOSED.**

References: Kitaev–Shen–Vyalyi (2002); Marriott–Watrous (2005); Aharonov–Arad–Vidick (2013); Bausch et al. analysis of clock Hamiltonians (2018).
