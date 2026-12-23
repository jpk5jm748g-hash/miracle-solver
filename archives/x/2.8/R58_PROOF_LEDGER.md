# Quantum PCP R58 — exact local proof-verification ledger

**KST:** 2026-11-19  
**Author:** Han Jae Jun — Chungnam National University  
**Authority:** R57 cumulative source + R10 original 70-page archival PDF; R58 new theorem in `R58_ADDITION.tex`.

## R58.1: Rational local effect repair — CLOSED

For an exact (possibly irrational) local effect `0 <= B <= I`, rational Hermitian `C`, and rational certified norm error `||C-B|| <= eta`, the rational matrix `D=(C+eta I)/(1+2eta)` satisfies `0<=D<=I`, unchanged local support, and `||D-B||<=2eta/(1+2eta)` on the full tensor-product Hilbert space. Operator inequalities follow directly from `-eta I<=C-B<=eta I`; no commutativity assumption.

## R58.2: Weight normalization bound — CLOSED

For true convex weights `w` and nonnegative rational approximants `r` with `sum|r-w|<=epsilon_w`, setting `p=r/sum(r)` gives `||p-w||_1<=2 epsilon_w`. For any positive contractions `B_a`, `||sum(p_a-w_a) B_a||<=epsilon_w`. Proof uses zero total signed weight and positivity.

## R58.3: Complete finite-precision coupled QG-3/QG-4 compiler — CLOSED with supplied-certified-input premises

**Required certified input:** `0<=F<=I`, isometric encoder `V`, exact CPTP left inverse `D`, positive `k`-local `B_a`, nonnegative convex weights `w`, and `K-C_F>=delta I`, `V* K V<=U_F` with `C_F=3I/32+D*(F)/2`, `U_F=5I/32+F/2`, `0<delta<=1/16`.

**Required precision contracts:** `epsilon_w<=delta/128`, `eta<=delta/256`, nonnegative rational raw weights, rational local Hermitian matrices with certified norm distance `eta` from original effects. Zero true weights may have small rational error. The stated contracts are **mathematical premises**; the compiler cannot verify unknown true inputs from their approximations.

Let `h` = number of retained distinct supports, `M=ceil(4 max(h-1,1)/delta)`, `e=epsilon_w+2eta/(1+2eta)<=delta/64`, and `alpha=e/(5/32+e)<=delta/10`. Group the repaired local effects by support; perform one-sided integer floor quota allocation; then damp by `(1-alpha)`. The full-state Loewner estimates are

```
-(e+R/M) I <= K^- - K <= e I,   0 <= R <= h-1, R/M <= delta/4.
K_out - C_F >= (delta-e-R/M-alpha) I >= (203/320) delta I.
V* K_out V <= U_F  [including saturated input completeness].
```

All output effects are nonzero rational `0<=g<=I` and local to original supports. The zero-slot elimination uses a same-support splitting that preserves the exact average. The number of listed effects, as well as the arithmetic runtime for fixed `k` and explicitly supplied data, is polynomial in `(h,1/delta, input bit length)`.

## R58.4: Exact noncommuting saturated-completeness example — CLOSED

Two physical qubits, one logical qubit, partial-trace decoder, `F=P=|1><1|`, isometric embedding `|x>->|x0>`, true local weights `(7/19,12/19)`, `B1=5I/32+(P tensor I)/2+(X tensor I)/64` (one-local), `B2=5I/32+(P tensor I)/2-(7/768)(X tensor I)+(I tensor P)/16` (two-local). The effects do not commute, and `K=5I/32+(P tensor I)/2+(3/76)(I tensor P)`. Soundness source margin `delta=1/16`; encoded completeness **saturated**. Rational weight errors `r=(w1+10^-5,w2-10^-5)` imply `epsilon_w=1/50000`; rational local effect approximation error `eta=1/100000`.

Compiler produces `M=64`, floor quotas `q=(23,40)`, `R=1` and 64 nonzero rational effects with full-state soundness lower margin `364006689519440617/7814812563125400000 > 203/5120` and exact encoded completeness. The exact 4x4 and 2x2 PSD tests pass **all principal minors**. Noncommutation persists.

## R58.5: Numerical and software handoff — VERIFIED, not a proof replacement

- `verify_r58.py`: exact-rational physical and encoded matrix checks, exact PSD contractions, all principal minors, and 57 independent integer-quota resource configurations; PASS.
- `r58_compile.py`: real input/output exact-rational compiler for explicit approximation contracts; its result for `R58_EXAMPLE_INPUT.json` matches full-matrix direct reconstruction; PASS.
- Matrix norm *input* error bounds and supplied coupled source certificate are not inferred from finite tests.
- No new QMA-hardness reduction was asserted.

## Exact remaining source interface

**NOT CLOSED:** Construct, for every succinct QMA-hard Local Hamiltonian source, the required fixed-`k` local convex mixture with a source-independent `delta>0` and certified full-state QG-3 plus encoded QG-4, in uniform deterministic polynomial time. R58 improves the finite-bit **serialization handoff only**. It is not a proof of unconditional constant-relative-gap Quantum PCP.
