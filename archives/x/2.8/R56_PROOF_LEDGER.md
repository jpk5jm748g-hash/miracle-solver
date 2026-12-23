# QPCP R56 — deterministic support-aggregation and exact certificate ledger

**Date:** 2026-11-19 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Inherited authority:** full R55 cumulative LaTeX and proof ledger; original R10 70-page PDF preserved without changes.

## R56.1 — Exact support aggregation: CLOSED

**Input:** An explicitly supplied finite mixture `K=sum_i p_i A_i`, with rational or real nonnegative weights summing to one, and local positive contractions `A_i` supported on sets `S_i` of cardinality at most fixed `k`.

**Construction:** For each distinct support `S`, compute `w_S=sum_{i:S_i=S}p_i` and `B_S=(sum_{i:S_i=S}p_i A_i)/w_S`, expressed only as a `2^|S|` local matrix. Then `K=sum_S w_S B_S`, where `B_S` is a positive contraction and the number `h` of distinct supports is at most `min(m,|E|)`. The algorithm is *exact rational* for rational local inputs. **No commutativity hypothesis** occurs.

## R56.2 — Rational largest-remainder allocation: CLOSED

For any integer `M>=1`, allocate `n_S=floor(M w_S)` plus one on the largest `M-sum floor(Mw_S)` fractional remainders. Then `sum_S n_S=M`, `|n_S/M-w_S|<=1/M` and the exactly computed rational `rho=sum_S|n_S/M-w_S|<=h/M`. Therefore `||K_int-K||<=rho` by `||B_S||<=1`. No randomness, spectral computation, or search over `2^N` matrices.

## R56.3 — Deterministic full-state QG-3 and encoded QG-4 compiler: CLOSED within certified input interface

Let `C_F=3I/32+D*(F)/2`, `U_F=5I/32+F/2`, `0<=F<=I`, `V` an isometric encoder and `D` its exact CPTP left inverse. **Premise:** an explicitly supplied mixture `K` with the **independently certified** coupled inequalities `K-C_F >= delta I` and `V*KV <= U_F`, where `0<delta<=1/16`.

Set `M=ceil(16h/delta)`. Form `rho` by the R56.2 exact rational allocation, `eta=(32/5)rho`, and output `n_S` copies of `(1-eta)B_S` with original allowed supports.

Exact verified identities and inequalities:

- `0<=rho<=h/M<=delta/16`, so `0<=eta<=1/40` and each output term remains a positive contraction.
- `K_M-C_F >= (delta-rho-eta)I = (delta-37rho/5)I >= (43delta/80)I` on **all physical states**, not merely encoded states.
- `V* K_M V <= (1-eta)(U_F+rho I) <= U_F-eta*rho I <= U_F`, since `U_F>=5I/32` and `eta*5/32=rho`.
- When `rho=0`, `eta=0` and the original coupled margin is unchanged exactly.

The constructor uses only rational arithmetic on explicitly supplied local matrices; it does not require `V`, `D` or `F` as executable inputs once the input inequalities are certified. For fixed `k` and inverse-polynomial `delta`, it runs in deterministic time polynomial in the explicit mixture description length and output length. This improves the R55 **conditional algorithmic handoff**, not QMA-hardness.

## R56.4 — Geometric support count: CLOSED under explicit finite-range hypotheses

For fixed `k`, `h<=sum_{j=0}^k binom(N,j)=O(N^k)`; therefore `M=O(N^k/delta)`. If every allowed support lies in one radius-`r` ball of a bounded-degree graph, and `b_r` bounds the number of vertices in such a ball, `h<=N sum_{j=0}^k binom(b_r,j)` and `M=O(N/delta)` for fixed `r,k,b_r`. These conditions apply only to appropriately specified finite-range physical `T^3`, solid-torus and physically valid Möbius seam embeddings. Relabeling a graph does **not** create nearest-neighbor support locality.

## R56.5 — Exact rational code and independent finite checks: VERIFIED

- `r56_compile.py`: standalone exact-rational deterministic local compiler, input and output JSON with rational real/imaginary matrix entries, a compressed multiplicity representation and an optional expanded same-weight list. It explicitly labels the source full-state SDP inequalities as **premises**, not verified by the program.
- `R56_EXAMPLE_INPUT.json`, `R56_EXAMPLE_OUTPUT.json`: independently inspectable noncommuting 2-local instance with nonconstant logical filter `F=|1><1|`, code isometry `V:|b> -> |b00>`, and exact decoder with `tau=|0><0|`. Original completeness is saturated and full-state source soundness has margin `delta=1/16`.
- For support weights `7/19,12/19`: `h=2, M=512, counts=(189,323), rho=7/4864, eta=7/760, certified_margin=1261/24320`. The two local support effects genuinely fail to commute; their physical operators are positive contractions.
- `verify_r56.py` checks **9 complete physical matrix** cases for `N=3,4,5`, including noncommuting effects and saturated completeness; **700 exact-rational** largest-remainder allocations. These finite checks corroborate the separate general proof in `R56_ADDITION.tex`.

## Exact unresolved reduction interface — NOT CLOSED

R56 requires the feasible positive-margin mixture and a certified `delta` as mathematical inputs. It **does not** provide a uniform deterministic polynomial-time algorithm that, given an arbitrary succinct QMA verifier, constructs such a mixture with fixed physical locality and constant `delta`. The QMA-hard constant-normalized-gap Quantum PCP conjecture therefore remains NOT CLOSED. The Gaussian spectral filter's positivity, existence of the coupled SDP certificate, and the physical locality of any geometric embedding must be established in the actual input instance; they are not presumed automatic from names of the four tools.

## Verdict

| Interface | Verdict |
|---|---|
| Rational support grouping for noncommuting local effects | CLOSED |
| Deterministic exact-rational balanced allocation | CLOSED |
| Full-space QG-3 and encoded QG-4 with 43/80 input margin | CLOSED, input certificate supplied |
| Explicit-mixture deterministic polynomial-time implementation | CLOSED |
| Fixed-radius geometry count O(N/delta) | CLOSED, stated bounds |
| General QMA-verifier to certified positive-margin mixture | NOT CLOSED |
| General Quantum PCP QMA-hard constant-relative-gap theorem | NOT CLOSED |
