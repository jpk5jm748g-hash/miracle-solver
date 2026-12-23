# QPCP GTSM R49 — Exact Local Proof Ledger

**Date:** 2026-11-11 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** `QPCP_GTSM_R49_CUMULATIVE_20261111.tex`, `R49_ADDITION.tex`, and the 232-page cumulative PDF (new R49 pages 158–161, archival R10 last 70 pages).  
**Overall project goal:** fixed-locality, constant-relative-gap, QMA-hard Quantum PCP with Gaussian / T³ / Möbius / Solid Torus structure.  
**Overall verdict:** **NOT CLOSED**. All R49 local theorems below are explicitly scoped; none claims the general QMA-hard compiler.

## R49.1 Universal complement completion — CLOSED

- Arbitrary finite-dimensional logical and physical spaces; logical positive contraction `0 <= F <= I`; any isometry `V` into the physical space; `P=VV†`, `Q=I-P`; any state `tau` used to reset the complement.
- Canonical decoder `D(rho)=V†rho V + Tr(Q rho)tau` is CPTP and satisfies `D(V rho V†)=rho`.
- Exact adjoint: `D*(F)=VFV†+Tr(tau F)Q`.
- Define **ideal global** `G=VFV†+Q`, `Kbar=I/8 + G/2`. Then `0<=G<=I` and
  - `Kbar-3I/32-D*(F)/2 = I/32 + (1-Tr(tau F))Q/2 >= I/32` on the entire physical Hilbert space.
  - `5I/32+F/2-V†Kbar V = I/32` on the logical Hilbert space.
  - Exact ground energy `lambda_min(Kbar)=1/8 + lambda_min(F)/2`.
- These are **global** operator statements, not a uniform fixed-locality construction. The `Q` complement projector generally has extensive support.

## R49.2 Perturbative k-local handoff — CLOSED (implication only)

- If an explicit normalized `k`-local positive-contraction term list `G_local=(1/M)sum e_j` approximates the ideal `G` in operator norm to `eta<1/16`, the listed terms `g_j=I/8+e_j/2` satisfy QG-3/QG-4 with margin `1/32-eta/2`.
- For any source filter YES/NO gap `b-a>0`, the normalized output gap is at least `(b-a)/2-eta`.
- The assumption that such a term list exists for **all** QMA-hard inputs is **not** proved. This certificate can be stronger than needed for Quantum PCP, so the negative examples below do not refute other approaches.

## R49.3 Parity-copy Fourier certificate — CLOSED

- Coherent isometric parity copy `V_copy|x>=|x>|parity(x)>` on `n+1` physical qubits.
- `W=Z_f * product_i Z_i`; `P=(I+W)/2`; `Q=(I-W)/2`; logical `F=(15/16)(I-product_i Z_i)/2`.
- Exact ideal completion Pauli expansion:
  `G=(1/2+f/4)I -(f/4)Z_f -((2-f)/4)W -(f/4)Z_omega`, `f=15/16`.
- Unique full-weight coefficient `Tr(WG)/2^(n+1) = -17/64`. Every sum of operators with support at most `n` has zero coefficient on `W`; therefore `||G-A|| >= 17/64`. This blocks the **operator-norm approximation handoff** with `eta<1/16` for this particular parity-copy encoding.
- In the NO source `F=I`, flag-only `Kbar=I/8+P_flag/2` has an invalid-code physical vector with energy `1/8` versus required QG-3 energy `19/32`, an exact QG-3 deficit of `15/32`. This is not a universal quantum-PCP impossibility result.

## R49.4 T³ solid-torus/Möbius parity routing — CLOSED (restricted source)

- Logical domain `Lambda_L=C_L x P_L x P_L`, `n=L^3`, `L>=3`, a cubical solid torus inside ambient periodic T³; real flat Möbius line-bundle holonomy sector `s` defined by `(-1)^s` on the core.
- Twisted parity projector `Pi_s=(I-(-1)^s Z_omega)/2` and Gaussian filter `F_s=I-exp[-(ln16)Pi_s²]=(15/16)Pi_s`.
- Explicit nearest-neighbor CNOT aggregation along x, then y, then z, with one optional root X: `n-1` CNOTs and `3(L-1)+s` layers, and `U_s†P_root U_s=Pi_s`.
- Since `V=U_s` is a **surjective unitary encoding**, there is **no code complement** (`Q=0`). Its unitary decoder has `D*(F_s)=(15/16)P_root`.
- Explicit **noncommuting** positive 1-local terms
  `g_0=I/8+(15/32)P_root`, `g_1=I/8+(15/32)P_root+X_root/64`, `M=2`.
  Both are in `[0,I]`; `[g_0,g_1] != 0`.
- Exact QG-3 and QG-4 residual operators are `I/32+X_root/128` and `I/32-U_s† X_root U_s/128`, so each has smallest eigenvalue `3/128` on its entire relevant Hilbert space.
- Exact ground-energy density `23/64-sqrt(901)/128 ≈ 0.12486982781556821`, independent of `n,s`, because only the root physical qubit is directly checked.
- Any NN two-qubit circuit with `U†Z_root U=± Z_omega` must have depth at least `floor(L/2)+2(L-1)` by support light cone and at least `n-1` two-qubit gates by support growth. The CNOT count is optimal and depth is Theta(L), sharp in scaling.
- **Scope:** This is an efficiently solvable global **parity** filter, not a QMA-hard verification problem. The phase `s` is a defined twisted parity-sector input. The checks are one-local after the *deep unitary change of coordinates*; no physical assertion that a generic QMA output can be routed this way is made.

## Independent finite checks

- `verify_r49.py` uses exact SymPy rational arithmetic for the 2×2 noncommuting flag matrices and canonical 4×4 complement decoder.
- Explicit Pauli coefficient checks for parity-copy sources `n=1,2,3,4,5` (physical dimensions 4–64), all exactly `-17/64`.
- GF(2) symbolic parity aggregation for `L=3,4,5,6,8` (n=27,64,125,216,512); exact root mask is `(1<<n)-1`, CNOT counts `n-1`, every gate is a nearest neighbor on `C_L x P_L x P_L`.
- Exact QG residual eigenvalues `3/128`, flag-only NO deficiency `15/32`, ideal completion residual `1/32`.
- Finite computations supplement rather than replace the all-L proofs.

## Build and retained material

- 232 A4 pages; new R49 statements on pp. 158–161; the historical R10 archive retains its original 70 pages in the final 70 pages and is additionally included byte-for-byte in the ZIP.
- Label scan: 647 inherited main-file labels + 24 R46 + 21 R47 + 17 R48 + 24 new R49 = **733 unique labels, zero duplicates**.
- Extracted page text of the 70 archived R10 pages matches the original R10 PDF and the preceding R48 cumulative PDF across all 70 pages. Two inherited small LaTeX overfull warnings remain; R49 adds zero new overfull warnings.
- ZIP CRC, per-file SHA256 manifest, and independent extraction/recompilation checked as described in status log.

## Terminal classification

R49 local theorems, explicit circuit implementation, and full-space restricted-source QG verification: **CLOSED**.  
Uniform polynomial-time *general QMA-hard* verifier-to-constant-density local-flag reduction with all-state soundness: **NOT CLOSED**.  
General fixed-locality constant-relative-gap Quantum PCP: **NOT CLOSED**.
