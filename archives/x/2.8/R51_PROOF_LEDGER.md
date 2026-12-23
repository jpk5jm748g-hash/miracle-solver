# Quantum PCP GTSM R51 — Exact Local Proof Ledger

**Date:** 2026-11-16 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Cumulative authority:** `QPCP_GTSM_R51_CUMULATIVE_20261116.tex` + compiled PDF  
**Independent short article:** `QPCP_R51_MAIN_20261116.tex` + compiled PDF.

## R51.1 — Exact hypergraph constrained positive local minimax theorem — CLOSED

For a nonempty explicitly specified support hypergraph E on n qubits, let

`t(E) = max_{p in simplex(E)} min_i sum_{S in E, i in S} p_S`.

Then for `Q_n = I - |0^n><0^n|` and **every finite normalized positive list**
`A = (1/M) sum_j a_j`, `0 <= a_j <= I`, `supp(a_j) subset S_j in E`,

`||A-Q_n|| >= (1-t(E))/(2-t(E))`.

There is exact equality with shifted local OR projectors, using a rational optimal primal distribution and finite repetition; the exact number of repeated terms need not be polynomial (an important resource qualification). All noncommuting lists are included in the lower bound. The proof uses a primal/dual hypergraph LP and exact one-hot expectation inequalities, and the upper bound uses the complete computational-basis spectrum.

The LP dual is the exact identity

`t(E)=min_{y in simplex(n)} max_{S in E} sum_{i in S}y_i`.

The R50 original cyclic result is recovered if every one of n translated k-site windows is permitted. For irregular E the bound may be sharper.

## R51.2 — Arbitrary quantum code with local escape — CLOSED

Let `V` be an isometry, `P=VV†`, `Q=I-P`, `0<=F<=I` with eigenvalue `a` on `psi`, and for every physical site an on-site unitary `U_i` satisfy `P U_i P = 0`. Then for every admissible hypergraph-restricted normalized positive list:

`||A-(V F V†+Q)|| >= (1-a)(1-t(E))/(2-t(E))`.

An intended error `eta < (1-a)/2` consequently requires

`t(E) >= (1-a-2eta)/(1-a-eta)`.

This is an exact general quantum-space lower bound, not restricted to diagonal terms or unentangled code states.

## R51.3 — Deterministic rational polynomial-term near-optimal construction — CLOSED

For a rational `0<delta<=1`, the algorithm computes an optimal rational primal LP distribution `p*`, then uses rational exponential potential

`Phi_l = sum_i beta^{-c_i(l)} R_i^{M-l}`, `beta=1+delta`, `R_i=1-q_i+q_i/beta`.

Each step chooses among explicitly listed edges the candidate minimizing the potential; conditional-expectation averaging makes this deterministic. For

`M = ceil(4(1+ceil(log_2 n))/delta^2)`

all sites occur more than `(t(E)-delta)M` times and

`||A_M-Q_n|| <= eps(E)+(1-eps(E))*delta`.

The proof uses the Bernoulli exponential Hoeffding lemma only to certify the **deterministic** potential bound; the code uses rational arithmetic. Complexity is polynomial in the explicit input and `1/delta` (not in binary `log(1/delta)` if delta is exponentially tiny). No claim of polynomial exact repetition in R51.1 is needed.

## R51.4 — Four-tool algebra/geometry interface — CLOSED within stated model

- Gaussian entire functional calculus of OR projectors: `O_S=(16/15)(I-exp[-(ln 16)O_S])`.
- Boolean Möbius inclusion-exclusion: `O_S = sum_{empty!=J subset S} (-1)^{|J|+1} product_{i in J} n_i`.
- `T^3`/Solid Torus cyclic core supplies the translated regular hypergraph: `t=k/n`.
- Möbius seam as a site relabeling preserves exact LP invariants; actual incidence changes require recomputation.

These geometric labels do not, by themselves, supply quantum-PCP gap amplification.

## Finite and archival checks

- `verify_r51.py` ran successfully, with **100 random finite hypergraphs** each giving exact-rational primal and dual certificates and full diagonal spectral verification.
- **6 explicit networks** checked with exact rational distributions and spectra; two were subjected to independent rational greedy derandomization.
- **5,334 Boolean Möbius and Gaussian projector identities** verified on finite input bitstrings.
- R50 total old source labels retained without duplication; new R51 labels counted separately during packaging.
- Previous R50 cumulative PDF: 236 pages; R51 cumulative PDF: 241 pages; independent R51 main article: 6 pages. Original 70 R10 archival pages remain visually identical at every page to R50's retained 70 pages.
- All generated PDFs A4 portrait; no new LaTeX overfull warnings in R51 main or cumulative.
- Additional package CRC / internal SHA and clean-room recompilation results are recorded in `STATUS_R51.txt`.

## Exact unresolved interface — NOT CLOSED

R51 **does not** construct a uniform deterministic polynomial-time compiler taking all QMA-hard verifier inputs to fixed-locality positive Hamiltonians with a constant normalized YES–NO energy gap and full physical-state soundness. The hypergraph theorem concerns a stronger code-complement operator-norm approximation model and does not exclude weaker QG certificates or alternate encodings. General Quantum PCP remains NOT CLOSED. Combinatorial soundness alone, including the Bafna--Nguyen--Zhang arXiv:2610.04952 2026 construction, is not asserted to yield the missing full quantum energy-density implication.
