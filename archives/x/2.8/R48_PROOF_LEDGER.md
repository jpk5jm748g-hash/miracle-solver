# QPCP GTSM R48 — Exact Proof Ledger

**Date:** 2026-11-11 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** `QPCP_GTSM_R48_CUMULATIVE_20261111.tex` and `R48_ADDITION.tex`; A4 cumulative PDF, 228 pages (new R48 pp. 153–157, archival R10 last 70 pages).  
**Research objective:** General QMA-hard constant-relative-gap fixed-locality Quantum PCP via Gaussian / T^3 / Möbius / Solid Torus four-geometry.  
**Global theorem verdict:** **NOT CLOSED**. No false claim of a full quantum PCP proof.

## R48.1 — QG-3/QG-4 force positive-density local logical readout: CLOSED

- Inputs: *arbitrary* finite-dimensional logical and physical systems, a perfect CPTP decoder `D(VρV†)=ρ`, a positive logical filter `0≤F≤I`, and physical positive contractions `K=Σg_j` of locality ≤k.
- Premises: `K/M ≥ (3/32)I+(1/2)D*(F)` globally and `V†(K/M)V ≤ (5/32)I+(1/2)F` logically.
- If `f+>f-` are extreme spectral values of `F`, and `σ±` encode corresponding eigenvectors, then each test support `S_j` has local trace distance `T_j=(1/2)||σ+^{S_j}-σ-^{S_j}||_1`.
- Exact theorem: `(1/M)ΣT_j ≥ c_F=(f+-f-)/2−1/16`. The fraction of tests with `T_j≥c_F/2` is at least `c_F/(2−c_F)` when `0<c_F≤1`.
- Gaussian filter contrast `f-=0`, `f+≥15/16` yields exact constants **mean ≥13/32**, **threshold 13/64**, **fraction ≥13/51**.
- Proof: perfect decoding compresses the adjoint filter to `F`; subtract the encoded QG-4 upper expectation from the QG-3 lower expectation; use trace-distance variational duality for each physical effect; conclude with a bounded random-variable averaging inequality.
- Strong consequence: no *final* encoding of quantum code distance `d>k` can satisfy both QG certificates for a logical filter of spectral spread `>1/8`. An approximate-erasure pair requires max k-local trace distance ≥`c_F`.
- **Scope constraint:** this is a statement about the *final physical encoding* used in QG-3/QG-4; it does not apply the source CSS distance to a distinct later compiler.

## R48.2 — uniform noncommuting topological flag lift: CLOSED

- Source: any bounded-incidence CSS chain complex of R47 with `m≥2` local positive stabilizer projectors `S_j`, support ≤s0, and an efficiently computable Clifford encoding `V_C` from symplectic elimination.
- Append one logical and one physical flag `f`; logical source `H_f=P_f=|1><1|_f` and Gaussian entire filter `F_f=I−exp[−(ln16)H_f²]=(15/16)P_f`.
- Explicit list (each of length at most `s0+1`):

  `g_j=(1/8)I+(15/32)P_f+(1/32)S_j+ε_j X_f`,

  with `ε_j=1/128` for even `j`, zero for odd `j`. Let `K_f=Σg_j`, `M=m`, `εbar=floor(m/2)/(128m)`.
- Term normalization: `(15/128)I ≤ g_j ≤ (81/128)I`, hence each is PSD and ≤I. Commutators are nonzero for distinct `ε_j`, and the sum fails to commute with the flag energy.
- The decoder inverts the Clifford, traces the syndrome, and preserves the flag *for all physical states*, hence `D*(F_f)=(15/16)P_f` exactly.
- Residuals:

  `R3=(1/32)I+(1/32) Sbar+εbar X_f≥(7/256)I`,

  `R4=(1/32)I−εbar X_f≥(7/256)I`.

  The lower bound is uniform in topology and size because `1/384≤εbar≤1/256` and `Sbar≥0`; exact sharp smallest residual is `1/32−εbar`.
- Exact *unrestricted* physical ground-energy density:

  `lambda_min(K_f)/M=1/8+15/64−sqrt((15/64)^2+εbar²)`.

  The minimum occurs in the nonempty CSS code sector; no numerical many-body diagonalization is needed.
- For the regular T^3 / solid-torus / Möbius-reflection CSS cellulations, `s0≤6`, so the compiler's listed terms are at most **7-local** and there are `m=poly(N)` of them.
- **Scope constraint:** the flag's value is directly encoded, not derived from arbitrary QMA verification. This construction does not prove QMA-hardness.

## R48.3 — exact triangular-clock leakage bound: CLOSED

- Standard legal Feynman–Kitaev path propagation `H_prop=(1/2)Σ A_t A_t†` with its transported work history, clock legality terms annihilating legal clock vectors, and a satisfiable initialization constraint.
- Assume all rejection checks act only on labels `t≥t_*`, `t_*≥1`.
- Use normalized legal trial amplitudes `a_t=max(t_*−t,0)`. Clock norm squared is `S=t_*(t_*+1)(2t_*+1)/6`.
- Exactly `t_*` propagation differences are ±1; initialization and all late output penalties vanish.
- Rayleigh–Ritz result: `lambda_min(H_total) ≤ 3/[(t_*+1)(2t_*+1)]` irrespective of NO acceptance and number of late checks.
- For `t_*=Omega(T)`, the absolute energy upper bound is `O(T^-2)`. This concerns the explicitly described direct path-clock architecture only.

## R48.4 — bounded-jump graph spectral gap versus exact direct CNOT locality: CLOSED

- For a clock graph on `0,...,T` with maximal degree `Δ`, maximal chronological edge span `s`, and scalar Laplacian `L_G=(1/2)Σ_edges(|u>-|v>)(<u|-<v|)`, test the centered vector `z_t=t−T/2`.
- Exact bound: `lambda_2(L_G) ≤ 3 Δ s²/[T(T+2)]`.
- Therefore constant graph gap and constant degree require an edge with span `s=Omega(T)`.
- For the explicit CNOT verifier with gates `U_t=CNOT(t→t+1)`, transport across a clock edge `u<v` spreads one computational one across all work qubits `u+1,...,v+1`; the exact direct work unitary has support at least `v−u+1`.
- **Scope constraint:** excludes exact *single-edge direct* propagation terms of fixed locality for this circuit; does not refute mediated or gadgetized reductions with separate soundness certification.

## Independent finite checks and build audit

- `verify_r48.py` checks an independent 3-qubit CSS + flag example with 8×8 physical matrices and exact abstract constants; both QG residual eigenvalues reach **7/256**, positive-check normalization holds, the listed checks and total Hamiltonian are genuinely noncommuting with the flag energy.
- Exact rational combinatorics checks all `m=2,...,999` for the uniform margin; 101 triangular-clock trial states (Fractions, no floating-point error); scalar clock graph check on four sizes; four CNOT work-support intervals.
- New R48 labels: **17**, distinct; retained main-source labels: **647**; retained R46/R47 addition labels: **24+21**; total **709 unique**, none duplicated.
- Recompiled R48 twice with pdfLaTeX to stabilize references and table of contents. 228 A4 pages, new theorems printed on 153–157. No new overfull lines; two inherited paragraphs have 2.806 and 2.217 pt overfull warnings.
- The archived original R10 file is retained byte-identically; all 70 final appended pages have extracted text identical to corresponding R10 pages (minimal raster antialiasing differences when rendered after PDF embedding; no claim of pixel identity).
- The source ZIP must contain the current main TeX, R46/R47/R48 additions, all referenced original figure PDFs, R10 archive, current and directly required verifiers/ledgers. It must *not* embed R47 compiled main PDF or obsolete prior ZIPs.

## Endpoint

The R48 positive construction demonstrates that four-geometry topology and entire Gaussian filtering can coexist with locally readable logical-energy flags, noncommuting bounded-locality positive tests, and whole-physical-state QG-3 plus exact encoded QG-4 at constant margins. The unresolved exact interface is the **uniform polynomial-time, QMA-hardness-preserving verifier-to-local-flag construction** with full-state normalized soundness, not the local algebra of an already provided flag. The general fixed-locality constant-relative-gap QMA-hard Quantum PCP claim remains **NOT CLOSED**.
