# V17 cumulative — physical Born-purity transfer and inverse-length volume regime

**Release:** 2026-11-26 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** `Exact_Criticality_Monitored_Graph_States_V17.tex` and matching 98-page A4 PDF.  
**Predecessor:** V16 ZIP SHA-256 `77449a3c9d65666ef03b2223b94c265b6d9364a8b082029794499f3457cfd863`. All 134 manifest entries verified against the extracted authoritative ZIP.

## New local theorem ledger

| ID | Statement | Verdict |
|---|---|---|
| V17.1 | Exact physical Born purity inequality, including zero-weight outcomes: P <= sqrt(d^m sum t_x) | CLOSED |
| V17.2 | Positive two-copy Haar transfer with measured-site onsite twirl, mismatch cost, and open-chain idle endpoint merge | CLOSED |
| V17.3 | Lemma 32.1: every transfer history has at least (n-m')_+ mismatched updates in N=2n layers | CLOSED |
| V17.4 | Theorem 32.2: explicit initial-state-uniform Born-purity bound at period endpoints; independent inhomogeneous monitoring extension | CLOSED |
| V17.5 | Corollary 32.3: inverse-length weak monitoring p_N <= a/N, 0<a<a_*(d), yields exponential purity decay, mean and high-probability volume law for every Renyi order | CLOSED for the specified size-dependent rate |

For qubits a_*(2)=0.1917077389995... is a sufficient coefficient, not an exact transition point. At p_N=1/(8N), the proved decay exponent per half-chain site is c=0.03882316347315...; the mean min-entropy is at least cn/2 and the probability that min-entropy is less than cn/4 is at most exp(-cn/2). No finite-size fit is used. The same argument applies to independent nonidentical masks with the stated total expected measurement budget.

## Remaining fixed-rate interface

**OPEN:** for size-independent p>0, the scaled two-copy collision bound charges every measurement in an N-layer block and has a positive O(N^2) contribution opposing a negative O(N) term. The resulting purity bound becomes trivial. Removing the bulk contribution or controlling the normalized conditional Schmidt spectrum is not achieved by the current proof. An exponential Born-purity estimate at some fixed positive p, or another extensive entropy lower bound, and a separate proof of the positive-order bulk critical point and exponents are still required. No claim of full general bulk criticality is made. The solved graph-state, boundary-storage, Hartley and high-rate interfaces retain their original scope.

## Verification and provenance

- Predecessor manifest: 134/134 PASS (validation/v17_predecessor_sha256_check.log).
- Fresh V15, V16, V17 programs exited 0 (validation/v17_fresh_regression.log). V1–V14 previous pass logs are retained from the verified V16 archive; these fourteen programs were not freshly rerun in V17.
- V17 new oracle: 112 rational local Haar trace identities, 112 independent two-qudit Dirichlet controls, all 65,536 four-site four-layer masks (4,096 distinct merged masks), 137 independent min-plus path checks, and 6,561 direct rational physical records across 256 masks. Finite Haar calculations are exact moment integrations, not random Haar simulations.
- V17 proof audit is local to the new transfer, path-count, Born and stationarity interfaces and selected literature, not an independent line-by-line reproof of all historical results.
- 98 A4 portrait pages rendered and contact sheets inspected. No out-of-page text blocks, blank pages, overfull warnings or undefined references in the final check.

---

## Historical V16 ledger (preserved)

# V16 cumulative — fixed-rate generic bulk Hartley and stationary Born-purity audit

**Release:** 2026-11-25 (KST)  
**Authority:** `Exact_Criticality_Monitored_Graph_States_V16.tex` and matching PDF, 94 A4 portrait pages.  
**Predecessor:** V15 ZIP; 127/127 manifest entries verified before reproduction (see validation/v16_predecessor_sha256_check.log).

## New theorem interfaces (Section 31)

| ID | Exact scope | Status |
|---|---|---|
| V16.1 | Generic Haar full-record Schmidt rank equals $d^m$ for product bottom; lower bound for arbitrary pure bottom with full first matching. $m$ is the intact-edge terminal min-cut. | CLOSED in stated architecture; known generic Hartley correspondence, derived explicitly |
| V16.2 | Fixed-rate stationary Hartley $S_0$: extensive lower bound with exponentially high probability for $0<p<1/2$; bounded mean for $p>1/2$. | CLOSED off criticality, with Kesten FPP input and V15 area bound. Critical-point scaling not certified here. |
| V16.3 | Polynomial monotone brackets for physically normalized Born purity, including zero-weight records; finite Haar integration is rational at rational p. | CLOSED |
| V16.4 | Exact geometric reset-age renewal identity and two-sided finite truncation bounds for fixed-size stationary purity. | CLOSED |
| V16.5 | If stationary purity decays exponentially in half-chain size, every positive Renyi order has extensive expectation and an exponentially high probability volume law. | CLOSED implication only; antecedent OPEN |

## Outstanding physical bulk criticality

**NOT CLOSED.** In the same homogeneous finite-dimensional Haar brickwork ensemble, fixed-positive-rate volume scaling for positive Renyi orders (including the von Neumann entropy), the location and existence of the corresponding sharp bulk transition, its critical scaling, and universality remain unproved. The Hartley result is not a bound on positive-order entropies. An explicit sufficient outstanding estimate is $P_{2n}(p)=E_{stat}Tr(rho_A^2) <= exp(-c(p)n)$ for a fixed $p>0$ and all sufficiently large $n$. The finite-size rational certification hierarchy does not yield this estimate uniformly in n. At fixed p its reset weight is $r=p^{2n}$ and the stated worst-case horizon grows like $r^{-1}$. The rank/min-cut proof and first-passage lower-tail theorem do not solve this spectral-weight problem. The generic positive-order bulk threshold must not be identified with the Hartley threshold 1/2 or the boundary-buffer threshold. The purity condition is sufficient for volume scaling, not necessary for mean von Neumann volume scaling, and would not by itself determine the critical exponents.

## Verification

- Fresh V1--V15 regression: all 15 programs exited 0. New V16 exact verification: exit 0. See validation/v16_full_reproduction.log.
- V16: 256 masks, min-cut/rank routing witnesses, 6561 rational quantum measurement records, 1024 exact purity brackets, ten two-qubit Beta-moment and sixteen renewal brackets. The algebraic routing matrices are witnesses, not implemented nonunitary gates. The two-qubit exact Haar purity is $1-(1-p)^4/5$ for the two-layer period.
- All 94 pages rendered; A4 portrait, no blank pages, no page-exterior text blocks, no overfull or undefined-reference warnings in final compilation. See validation/v16_pdf_preflight.json. Contact sheets inspected.
- Scope of audit: full predecessor file-integrity check, executable regression, new theorem proof checks, source/interface review and selected literature comparison. This is not an independent line-by-line reproof of every earlier theorem or a proof that no other relevant literature exists.

---

## Historical V15 ledger (retained; superseded only by the explicit V16 additions)

# V15 cumulative — persistent trajectory entropy and bulk-monitoring audit

**Release:** 2026-11-24 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Authority:** `Exact_Criticality_Monitored_Graph_States_V15.tex` and matching A4 PDF.  
**Predecessor:** V14 ZIP SHA-256 `3dd2f7e4bcce75d4a18f32cc6c29a5f01303fbd0c169cae372dcf21e67a6d63f`. All 121 predecessor manifest entries verified; see `validation/v15_predecessor_sha256_check.log`.

## V15 exact theorem ledger

| ID | Statement | Verdict and scope |
|---|---|---|
| V15.1 (Theorem 30.1) | Two mirrored finite-depth SWAP ladders, boundary preparation/reset, explicit classical flags; Kraus completeness for every control history; full-record invariant manifold | CLOSED |
| V15.2 (Theorem 30.1) | Every trajectory entropy is `k s_alpha(w)` for all Renyi orders, including non-Clifford unequal Schmidt weights | CLOSED |
| V15.3 (Theorem 30.2) | Unique reachable stationary label law `pi(k) proportional to ((1-p)/p)^k`; exact area/volume regimes, `p_c=1/2`, geometric tail, critical uniform distribution | CLOSED for the boundary-controlled persistent circuit; not iid bulk monitoring |
| V15.4 (Theorem 30.3) | Exact entropy critical-window law, density proportional to `exp(-u x)`, explicit W1 error, critical response | CLOSED |
| V15.5 (Theorem 30.4) | Complete finite transition spectrum, spectral gap, boundary decay exponent 1, inverse-gap exponent 2, joint critical-window gap, finite-time TV estimate | CLOSED for specified update clock |
| V15.6 (Sec. 30.4) | Fresh Gaussian-strength averaging, fixed common Gaussian stationary mixture, compensated T^3/local-frame and identical seam relabelling | CLOSED within explicitly stated protocols |
| V15.7 (Lemma 30.5) | Exact tensor-component rank bound for independent rank-one measurement masks, including initial-state bottom tensor | CLOSED |
| V15.8 (Theorem 30.6) | General open-chain brickwork, fixed local dimension: uniform mean and exponential-tail area law for independent bulk monitoring `p>1/2`; explicit bound for `p>2/3`; arbitrary pure initial state handoff | CLOSED, using Kesten and subcritical exponential decay |
| V15.9 (Theorem 30.7) | Haar two-copy projection convergence, nonzero size-dependent weak-monitoring volume-law bound, fixed-size stationary pure-state uniqueness for `p>0` | CLOSED in specified rate scaling; no fixed-positive-rate volume interval inferred |

## Exact remaining fixed-rate bulk interface

**NOT CLOSED:** For spatially homogeneous iid bulk measurements and generic finite-dimensional Haar/non-Clifford dynamics, no fixed `p>0` low-rate volume-law interval, exact bulk critical measurement rate, or corresponding bulk critical exponents are established by this manuscript. A sufficient next estimate is the exponentially small Born-weighted stationary purity `E_stat Tr(rho_A^2) <= exp(-c(p)n)` for some fixed positive p. Equation (in Sec. 30.6) gives the exact sum over unnormalized trajectory purities divided by the individual Born weights. This is a sufficient interface to volume scaling, not by itself a determination of the full critical point or critical exponents. The boundary-storage transition is discontinuous and is not a proof of conventional bulk universality.

## Reproduction and publication integrity

- V1--V15 regression: fresh execution, 15/15 programs passed; `validation/v15_full_reproduction.log`.
- V15 exact quantum-state checks: 48 push/pop transitions, 96 measurement outcomes, 30 rational stationary-chain cases, 20 exact characteristic polynomials.
- Independent non-Clifford bulk oracle: all 6561 location/outcome records, 256 conditional mask Born normalizations, 3780 nonzero trajectories with exact rational Schmidt-rank checks, 2781 zero-weight records retained in the probability ledger. No normalized state assigned to zero-weight records.
- V15 PDF: 90 A4 portrait pages; 26 figure captions and 4 table captions; no blank pages, page-boundary violations, undefined LaTeX references or overfull warnings in final preflight.
- The earlier V1--V14 theorem bodies, data, verifiers and figures remain in the package. See the historical V14 ledger below for scope of earlier results. File integrity uses `SHA256SUMS.txt` and the separate ZIP checksum.

---

## Historical V14 ledger (retained)

# V14 cumulative — local proof-verification ledger

**Date:** 2026-11-24 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Artifact:** `Exact_Criticality_Monitored_Graph_States_V14.tex` / matching A4 PDF  
**Cumulative basis:** V1–V13 original 73-page authority and its complete executable checks.

## Theorem-by-theorem closure

| ID | Exact statement and target observable | Proof/certificate | Verdict |
|---|---|---|---|
| V14.1 | Weighted local controlled-phase preparations and Z-monitoring instruments are CPTP with exact Born normalization | Diagonal computational amplitudes of constant modulus; Kraus sum | CLOSED |
| V14.2 | Conditioned on a survival mask, positive-probability local Bell distillability iff endpoints connected in the active graph | Off-path Z deletion and invertible path transfer matrices; LOCC on disconnected components | CLOSED |
| V14.3 | Uniform outcome-by-outcome path concurrence `>= 2a/(1+a^2)` | Product singular-value ratio and exact pure-state concurrence | CLOSED |
| V14.4 | Explicit heralded local Bell-filter probability `>=2a^2/(1+a^2)` | Schmidt-form local filter with complementary failure operator | CLOSED |
| V14.5 | Exact 3x3 controlled-S physical Bell-success lower bound `51/128-9 sqrt(2)/32 >0` | 128 integer survival masks, two independent path oracles; algebra over `Q(sqrt(2))` | CLOSED |
| V14.6 | Triangular-site percolation critical point/exponents for non-Clifford **distillability indicator** | Pointwise Boolean identity plus the established triangular-site percolation theorems | CLOSED for specified flag |
| V14.7 | Full-record, full-state local-frame covariance for arbitrary monitored instruments, including genuine non-Clifford gate representations | Kraus telescoping and local tensor factorization | CLOSED |
| V14.8 | Weighted monitored graph states satisfy `S_alpha<=|E_boundary|ln2` for every full record, including non-Clifford phases | Operator-Schmidt rank at most 2 per crossing edge | CLOSED |
| V14.9 | Arbitrary monitored local circuits satisfy `S_alpha<=ln(r0)+2g_boundary ln(d)` for every full pure trajectory | Schmidt-rank multiplication and local Kraus monotonicity | CLOSED |
| V14.10 | Explicit nearest-neighbor depth `<=2M+2` circuit generates `M ln2` half-chain volume entropy; full final rank-one monitoring gives zero | EPR creation and odd-even adjacent SWAP sorting | CLOSED |
| V14.11 | Full classical-quantum output trace distance `<=min(1,sum_j||U_j-V_j||)` | Diamond/trace-norm contraction and telescoping | CLOSED |
| V14.12 | Fixed-strength ZZ rotation changes two-qubit graph-state concurrence by `|cos(2 epsilon)|` and Bell overlap to `cos^2 epsilon` | Exact 2x2 amplitude determinant | CLOSED |

## Exact separation of physical observables

- **Boolean reachability** (V14.2/V14.6) is exact even for controlled-S, including weak but nonzero entangling edges. In the thermodynamic limit it can remain positive while physical per-shot Bell-filter success decreases with distance.
- **Actual deterministic Bell yield** is invariant for the locally conjugated circuit of V14.7, not for arbitrary non-Clifford controlled phases.
- **Ordinary fixed-cut bipartite entanglement** of the monitored graph state obeys the area law V14.8 for *every* measurement rate. Thus the percolation threshold is not a proved persistent-state volume-law/area-law transition.
- **Generic fixed-strength Haar/non-Clifford persistent-state MIPT:** no value of `p_c`, no universal `nu`, and no general thermodynamic entropy phase theorem follow from V1–V14. The exact missing interface is an equality or two-sided asymptotic connection between the general circuit's *trajectory entanglement entropy* and the percolation indicator; that identity is not present and fails for the studied reset graph-state entropy (V14.8).
- **Fixed coherent error per gate:** The exact bound V14.11 becomes noninformative when the summed gate action does not vanish with system size; no unsupported fixed-error universality assertion is made.

## Numerical and algebraic verification

- V1–V14 regression programs: recorded in `validation/v14_full_reproduction.log`; 14/14 must exit with code zero.
- 3x3 pinned-terminal survival masks: exact integer counts `(connected=51, disconnected=77)`, path length exactly 4 on every connected mask; symbolic positive Bell-yield bound in `Q(sqrt(2))`.
- Weighted paths of length 1–6: every X-outcome record checked by **independent** full computational-state sums and 2x2 transfer products; all positive-concurrence/filter bounds validated numerically.
- Arbitrary heterogeneous phases and non-Clifford local Z phases: separate statevector comparison.
- Clifford path endpoint: unit concurrence on every checked record.
- Full changing local-frame CPTP instrument (3 qubits, multiple gates): pathwise Kraus identity numerically tested, not substituted for the operator proof.
- Explicit coherent ZZ perturbations: tested against exact trigonometric formulas.
- M=1–5 crossing Bell-pair volume law via nearest-neighbor SWAP sorting: full Schmidt spectrum checked.
- Figures: PDF and PNG for concurrence and heralded filter probability; analytic lower bound distinguished from finite computed points.

## Manuscript/audit status

- Cumulative source contains the complete prior V1–V13 paper, plus V14 complete theorem/proof sections, concise journal-style abstract, Significance statement, additional references, and numbered figures with captions.
- A4 portrait, page text bounds, PDF rendering, missing-reference and overfull box preflight: see `validation/v14_pdf_preflight.json` and `validation/v14_pdflatex_pass2.log`.
- SHA-256 file manifest and ZIP integrity: see `SHA256SUMS.txt`, `validation/v14_package_integrity.txt`, and external `MIT_EXACT_CRITICALITY_V14_ZIP_SHA256.txt`.

**V14 verdict: CLOSED for the twelve specified local theorem interfaces. Generic non-Clifford stationary area-law–volume-law criticality is a distinct statement and is not designated CLOSED.**
