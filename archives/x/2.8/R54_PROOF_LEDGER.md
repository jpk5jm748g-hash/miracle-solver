# Quantum PCP GTSM R54: exact coupled-certificate proof ledger

**Author:** Han Jae Jun, Chungnam National University  
**Date:** 2026-11-17 (KST)  
**Cumulative authority:** `QPCP_GTSM_R54_CUMULATIVE_20261117.tex` / `.pdf`  
**Standalone paper:** `QPCP_R54_MAIN_20261117.tex` / `.pdf`.

## Definitions and allowed inputs

Let `H_L` and `H_P` be finite tensor-product qubit spaces, `E` a nonempty finite family of permitted physical supports, `V:H_L->H_P` an isometry and `D` a CPTP decoder with exact recovery `D(V rho V^*)=rho` for all logical density operators. Fix `0<=F<=I` and define

- `C_F=3 I_P/32 + D^*(F)/2`, acting on all physical states;
- `U_F=5 I_L/32 + F/2`, acting on logical states;
- `C_E=conv{ A_S tensor I_{S^c}: S in E, 0<=A_S<=I_S }`;
- `t_*=max{t: K in C_E, K-C_F>=t I_P, V^* K V<=U_F}`.

This **closed finite-dimensional convex model** equals the norm closure of finite equal-weight lists. The distinction between the closure and exact rational/integer-multiplicity test lists is explicit.

## R54.1 — Exact simultaneous primal/dual — CLOSED

The primal is an SDP over the local positive effects `0<=B_S<=p_S I`, `p_S>=0`, sum `p_S=1`, plus two one-sided LMIs. Its attained dual is

`t_* = min_{X>=0, Tr X=1; Y>=0} [ max_{S in E} Tr( (Tr_{S^c}(X-VYV^*))_+ ) - Tr(X C_F) + Tr(Y U_F) ]`.

Derivation uses the upper-bounding Lagrangian `t+Tr X(K-C_F-tI)+Tr Y(U_F-V^*KV)` and the local-effect support function. Strict primal feasibility at `K=epsilon I_P` for `0<epsilon<5/32`, sufficiently negative `t`, and strictly positive `p_S` establishes conic Slater and no duality gap. Dual attainment follows from the same strict completeness slack.

No claim of polynomial complexity in the number of succinctly described qubits is made. The physical SDP matrices can be exponential in `N`.

## R54.2 — Coupled local-indistinguishability witness — CLOSED

If a physical state `rho` and coded logical state `V sigma V^*` have exactly equal reductions on every allowed `S`, then the dual choice `X=rho, Y=sigma` yields

`t_* <= Tr(sigma U_F)-Tr(rho C_F)`.

This tests the two sides jointly, including arbitrary physical code-complement states.

## R54.3 — Sharp global parity example — CLOSED

On `n>=2` physical/logical qubits with `V=I`, `D=id`, `F_odd=(I-Z_1...Z_n)/2`, and **only proper supports**, the optimum is **exactly `t_*=-7/16`**.

- Primal optimizer: `K=5 I/32`.
- Dual optimizer: `X=F_odd/2^(n-1)` and `Y=(I-F_odd)/2^(n-1)`.
- Every proper-support partial trace of `X-Y` is zero, so the dual support penalty vanishes.
- Both primal and dual evaluate to `5/32-19/32=-7/16`.

This is a **specific exact local failure of direct parity implementation**, not a theorem forbidding arbitrary quantum-PCP reductions.

## R54.4 — Positive genuinely noncommuting local implementation — CLOSED

Set `R=(X_1+Z_1)/sqrt(2)`, `F=(I+R)/2`, `K=5I/32+F/2`, `g_+=K+X_1/64`, `g_-=K-X_1/64`. Both `g` are one-local positive contractions with nonzero commutator and `(g_++g_-)/2=K`. The coupled margin is exactly `+1/16`, the universal upper bound `U_F-C_F=I/16`.

The CNOT encoder `V|psi>=CNOT(|psi>|0>)`, decoder `D(rho)=Tr_anc(CNOT^* rho CNOT)` and conjugated two-local checks give the **same full-space margin** and encoded completeness equality. An encoded `|+>` becomes a Bell state.

## R54.5 — Geometry and Gaussian filter — CLOSED (specified maps)

A site permutation implementing an actual toroidal adjacency relabeling, Solid Torus incidence mapping, or Möbius seam maps `E` to `pi E`, `V` to `U_pi V`, and `D(rho)` to `D(U_pi^* rho U_pi)`. The two SDPs are unitarily equivalent; the optimum is unchanged. For a projector `F`, the normalized entire Gaussian filter `(I-exp(-tau F^2))/(1-exp(-tau))` equals `F` exactly. No locality improvement follows from the permutation alone.

## Precise final scope

| Item | Verdict |
|---|---|
| Coupled QG-3/QG-4 primal/dual SDP and attained optimum | CLOSED |
| Local indistinguishability joint witness | CLOSED |
| Global-parity exact margin `-7/16` | CLOSED |
| Noncommuting one-local and entangled two-local positive margin `+1/16` | CLOSED |
| Gaussian and explicitly specified 4-tool incidence covariance | CLOSED |
| Uniform deterministic polynomial-time fixed-locality QMA-hard constant normalized gap | **NOT CLOSED** |

The remaining general reduction must work for every succinct QMA verifier, emit a polynomial number of fixed-locality normalized positive terms, and prove constant normalized YES/NO ground-energy separation for all output quantum states. Its existence is **not an axiom or a consequence** of R54.

## Independent checks

- `python verify_r54.py`: 100 randomized proper-subset parity-reduction checks, 160 weak-dual tests for feasible local effects, exact rational parity constants, noncommuting one-local positive contraction/commutator checks, and CNOT full-space certificates.
- Compilation: `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_R54_MAIN_20261117.tex` and the analogous cumulative command.
- Cumulative R53 source-label set retained; historical original R10 source PDF appended unchanged (70 pages).
- The finite checks support, but do not replace, the analytic proofs.

## R54.6 — Universal sharp soundness-margin ceiling — CLOSED

Because the decoder is exact, `V^* D^*(F) V=F`. Compressing the soundness inequality and comparing with completeness gives `t<=1/16` for **every** admissible support family and physical system. R54.4 attains equality. This is an exact algebraic ceiling within the specified QG normalization, not a general complexity-theoretic limitation.
