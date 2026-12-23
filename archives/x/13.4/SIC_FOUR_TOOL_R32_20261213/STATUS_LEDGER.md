# Universal SIC-POVM — R24 cumulative exact certification ledger

**Current release:** 2026-11-28 (KST); previous dated entries retained  
**Author:** Han Jae Jun — Chungnam National University

| Proposition or certificate | Evidence | Status |
|---|---|---|
| R1–R16 cumulative exact assertions and finite certificates | Inherited 75-file source archive, `logs/R17_COMPONENT_VERIFICATION.txt` and `logs/R17_INCREMENTAL_CHAIN.txt` | CLOSED within their previously stated scopes |
| Every odd-dimensional Weyl sign skeleton is a phase stationary point; its full finite Fourier Hessian formula | Main Theorem R17.1, finite Weyl product identity | CLOSED |
| Dimension five, mask 38: complete $12\times12$ phase Hessian over $\mathbb Q(\sqrt5)$ | 144 ordered-triple derivatives and 144 independent $5\times5$ matrix-derivative identities | CLOSED |
| Exact Hessian signature $(n_+,n_-,n_0)=(2,10,0)$ | Fraction-only $LDL^\mathsf T$ factorization, 144-entry reconstruction, rational-square pivot sign comparisons | CLOSED |
| Dimension five: fixed 12-phase rational-Cayley witness, denominator $10^{20}$ | `code/verify_r17_exact.py`, 12 explicit signed integer numerators in `certificates/r17_exact.json` | CLOSED |
| Independent cubic moment equality in $\mathbb Q(\sqrt5)$ | Direct $5\times5$ cyclotomic cube and ordered Weyl cocycle sum | CLOSED |
| Strict cubic SIC deficit $0<\Delta_5<10^{-40}$ | Rational 160-digit integer-square-root enclosure of $\sqrt5,\sqrt6$ | CLOSED (near-SIC) |
| Rank-one spectral projection and squared-overlap variance $<2\cdot10^{-39}$ | R7 quantitative spectral rounding applied to R17 certified deficit | CLOSED (near-SIC) |
| Exact SIC construction in dimension five | Inherited R3 known exact algebraic construction; not deduced by rounding the R17 rational witness | CLOSED (previously known) |
| New internal exact $d=6$ algebraic fiducial proof | R6 is a certified near-SIC, not an exact equality | NOT CLOSED |
| WH-covariant SICs in every $d\ge2$ | No universal cubic saturation witness | NOT CLOSED |
| General SIC-POVM existence in every $d\ge2$ | Neither WH nor general universal existence proved | NOT CLOSED |

**Normalizer caution:** The relative cubic moment gap $g_5=1-T/(360\sqrt6)$ is not the SIC deficit. The exact relation is $\Delta_5=(12/25)g_5$. The fixed rational witness has $\Delta_5\approx2.65255947538994\times10^{-41}$ (decimal for display only), while $g_5\approx5.52616557372904\times10^{-41}$.

The additional R17 theorem and certificates do not require any unproved dimension-lifting conjecture or physical extrapolation from Gaussian, $\mathbb T^3$, $\mathbb Z_2$, or solid-torus components.

## R18 superseding entries — 2026-11-24 (KST)

| Proposition or certificate | Evidence | Status |
|---|---|---|
| R17 new internal exact d=6 algebraic fiducial proof | Grassl v2 Fig. 1 polynomial coordinates, corrected common scalar, physical real embedding, `verify_r18_exact_d6.py` | CLOSED (known exact construction, independently re-certified) |
| d=6 WH orbit Gram, twirl and projector identities | 35 nonidentity overlaps exactly 1/7; 1296 relative-displacement Gram checks; 36 Hermitian and 36 idempotence entries | CLOSED |
| d=6 exact cyclic quartic correlation and Gram blocks | 36 correlation and 72 block identities | CLOSED |
| All-dimensional exact quartic DFT and Parseval identity | Main R18 analytic proof | CLOSED |
| All-dimensional one/two parity-resolved Gram-block identity | Main R18 analytic proof; exact d=2,...,12 finite regressions | CLOSED |
| Simultaneous structured quadratic-amplitude row-isometry existence in arbitrary dimension | No general construction of common z satisfying all target blocks | NOT CLOSED |
| Uniform WH SIC existence / unrestricted SIC existence | No all-d zero-defect witness | NOT CLOSED |

The new d=6 certificate is independent of the R6 rational near-SIC, which remains a near-SIC only. The normalization squared denominator in the cited v2 text is 148384; the displayed polynomial coordinates require 48384. The exact verifier checks the discrepancy and corrected norm. The R18 universal identities are analytic theorems; finite regression tests do not establish all-dimensional existence. All prior R17 records are retained as historical ledger entries; the R18 d=6 row supersedes its R17 NOT CLOSED row.

## R19 — 2026-11-24 (KST)

| Proposition or certificate | Evidence | Status |
|---|---|---|
| All-dimensional isometric symmetric tensor lift and distance/variance bounds | Main R19 Theorem 25.1; exact multiplicity and inner-product regressions d=2,...,32 | CLOSED |
| All-dimensional polar–Takagi simultaneous projection and monotone squared distance | Main Theorem 25.2 | CLOSED |
| Local zero-distance convergence when horizontal Jacobian is injective; qubit contraction constant 1/2 | Main Theorem 25.3 | CLOSED (stated local scope) |
| Six-dimensional Grassl residual Jacobian rank 10 in characteristic zero | Main Theorem 25.4; 24/24 reduced points in F_421, exact modular rank | CLOSED |
| Six-dimensional local linear convergence at the exact Grassl fiducials | Main Theorems 25.3–25.4 | CLOSED |
| Integer degree-eight polynomial height, explicit positive-minimum gap and finite amplitude grid | Main Theorem 25.5; Jeronimo–Perrucci–Tsigaridas theorem | CLOSED |
| Fixed exact rational variance for dimensions 7,8,9,10,11,12: 0 < V < 10^-190 | `verify_r19_refined_exact.py`; 6/6 immutable witness replay | CLOSED (NEAR-SIC) |
| Global distance tends to zero from a prescribed initialization in every dimension | Neither monotonicity nor fixed-d near-SICs certify the global zero limit | NOT CLOSED |
| Every dimension has a simultaneous exact structured row-isometry | Equivalent to global zero minimum; no universal witness | NOT CLOSED |

The exact threshold is V < d/(d+1)^2 * beta_d, beta_d=(16 H_d 8^(2d))^(-2d*16^(2d)), H_d=2048*d^6. It is a sufficient certificate without assuming a prior SIC. None of the new six rational witnesses is claimed to meet it. R19's finite exact replay is logged in `logs/R19_EXACT_REPLAY.txt`; previous chain records are preserved. Universal WH/general SIC existence remains NOT CLOSED.

## R20 — 2026-11-24 (KST)

| Proposition or certificate | Evidence | Status |
|---|---|---|
| Exact d=12 WH SIC | Grassl 2005 Table 2, 144/144 integer quotient-ring quartic checks; R18 DFT | CLOSED (published construction, independently re-certified) |
| Exact d=12 characteristic-zero Jacobian rank 22 | 16/16 reduced points over F_1993, characteristic-zero minor transfer | CLOSED |
| Local linear convergence at the d=12 fiducial | R19 local theorem and R20 rank proof | CLOSED |
| All-dimensional quantitative two-block spectral descent | R20 analytic theorem; 360 finite numerical regressions | CLOSED |
| Convergence of both tensor iterates within D(T0)<min(c,1/2) | Uniform sufficient decrease and semialgebraic KL relative error | CLOSED (stationary limit, not necessarily zero) |
| All-dimensional finite algebraic critical-value gap and exact zero-distance entry criterion | R20 explicit polynomial critical equations, quantifier elimination, compactness | CLOSED (criterion, not evaluated in all dimensions) |
| Qutrit two-support exact orbit and O(k^-2) variance decay | Exact recurrence, 804 rational checks, 512 numerical checks | CLOSED |
| Arbitrary-d entrance below the first positive critical value | No general bound or constructive witness placing a seed in the certified region | NOT CLOSED |
| Universal simultaneous structured Gram isometry / WH SIC | No all-dimensional intersection proof | NOT CLOSED |

The d=12 exact witness differs from the retained R19 rational near-SIC. Dimension eight's inherited Hoggar certificate is Pauli-covariant, not a cyclic WH existence certificate. The R20 exact and numeric replay is logged in `logs/R20_EXACT_AND_NUMERIC_REPLAY.txt`. Prior results and logs are retained; a full historical replay is not claimed. The critical-value separation theorem certifies an algorithm in each dimension but its threshold has not been computed for arbitrary d. Neither convergence to a critical point nor numerical residual size alone implies zero.

## R21 — 2026-11-25 (KST): current superseding entries

| Proposition or certificate | Evidence | Status |
|---|---|---|
| All-dimensional integer critical system equivalent to R20 | Main R21, uncompressed row-reflection equations, degree at most four | CLOSED |
| Explicit lower bound on every positive critical squared distance | Main R21, polynomial separation on each connected component | CLOSED |
| Certified zero-distance entry using explicit stationary-gap lower bound | Main R21, R19 distance/variance and R20 convergence | CLOSED (sufficient condition) |
| Exact d=7 WH SIC | 49/49 quartic identities in integer quotient by t^4+2t^3+t^2+2t+1 | CLOSED (known dimension, independent proof) |
| d=7 characteristic-zero real Jacobian rank 12 and local convergence | 4/4 roots modulo 23, rank 12; R19 local contraction | CLOSED |
| All-dimensional cyclic cubic-phase seed spectrum and exact variance | Main R21 analytical proof; 17,423 exact cyclotomic regressions d=2,...,32 | CLOSED (upper bound, not exact SIC) |
| Historical verification driver replay | R8, accelerated R9–R17, R18, R19, R20: five exit codes zero, original certificates retained | PASS (specified drivers, not line-by-line formal proof audit) |
| Uniform entry below the first positive critical value | Explicit gap now bounded but no arbitrary-d seed with residual below it | NOT CLOSED |
| Uniform physical Hermiticity of arithmetic ghost construction | Separate arithmetic place-law condition not established | NOT CLOSED |
| Universal WH/general SIC existence | No proof of all-dimensional zero minimum | NOT CLOSED |

The d=7 exact real vector is distinct from the R19 rational near-SIC. The accumulated internally exact WH dimensions are 2,3,4,5,6,7,12; d=8 has an exact Hoggar Pauli SIC, not an internally certified cyclic WH witness. The cubic-phase trial state in a prime dimension p>=5 has variance (p-1)/(p(p+1)), not zero. The R21 stationary gap is a positive bound for every nonzero critical value, not a demonstrated universal seed threshold crossing. The archived finite regressions do not certify universal quantifiers; all such results are proved analytically in the cited sections.

## R22 — 2026-11-26 (KST)

| Proposition or certificate | Evidence | Status |
|---|---|---|
| Algebraic ghost Hermiticity defect and spectral rounding | Main R22 theorem; explicit sufficient entry condition | CLOSED (conditional interface) |
| Finite embedding comparison and Gaussian entrance preservation | Main R22 corollary | CLOSED (specified ghost and strict threshold) |
| Cyclic WH d=8 exact fiducials | Four known orbit-8b vectors; 256 quartic and 256 direct overlaps | CLOSED |
| d=8 phase-zero Jacobian rank 14 | 32 split reductions modulo 401 | CLOSED |
| Coprime moment factorization and constructive upper bounds | Main R22 analytic proof; 277 exact regressions; 176 improved dimensions | CLOSED (upper bounds only) |
| Uniform admissible arithmetic embedding or threshold witness | No all-dimensional construction | NOT CLOSED |
| Universal WH SIC and unrestricted SIC existence | Universal zero minimum not established | NOT CLOSED |

R22 verifies the R21 archive's 113 hashes and runs the new exact verifiers. Historical replay logs are preserved; the five historical drivers were not rerun in R22. The cyclic WH certificate supersedes the earlier reliance on a Hoggar/Pauli certificate for d=8.

## R23 — 2026-11-27 (KST): superseding entries

| Proposition or certificate | Evidence | Status |
|---|---|---|
| Prime cubic initializer is an exact polar–Takagi fixed point with positive residual | Main R23.1, full row spectrum and leading Takagi direction | CLOSED (algorithmic obstruction) |
| Cubic initializer strict projective variance local minimum at every prime p>=7; saddle at p=5 | Main R23.2, Fourier Hessian and Weil Kloosterman bound, 10 rational-interval mode classifications | CLOSED |
| Direct stationary gap in 2d real variables and normalized gradient convergence | Main R23.3; polynomial separation and KL descent | CLOSED (sufficient criterion) |
| Gaussian restart probability | Main R23.3 corollary | CLOSED (conditional on fixed-dimensional existence) |
| Improved ghost rounding V <= 2d delta^2 and exact overlap log-defect identity | Main R23.4 | CLOSED (arithmetic interface) |
| Universal construction entering the direct stationary-gap sublevel | No all-dimensional witness | NOT CLOSED |
| Universal physical arithmetic embedding | No proof of admissible modulus balance for all dimensions | NOT CLOSED |
| Universal WH/general SIC existence | Global zero minimum not established | NOT CLOSED |

R22 input hashes verified 119/119. R23 exact checks: 26,392 Gauss ratios, 435 row orthogonality comparisons, 10 small-prime interval Hessian classifications, 18 rational one-step descent inequalities, 91 canonical skew-part regressions. The exact internally certified dimensions remain 2,3,4,5,6,7,8,12. No new dimension is claimed exact. Historical logs and certificate bytes retained; no full historical replay or external reciprocity manuscript proof audit claimed. The positive-residual fixed point does not invalidate earlier sufficient conditions or the SIC conjecture.

## R24 — 2026-11-28 (KST): current superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Exact fixed-ghost simultaneous real-trace place test and count | Main R24 theorem, quadratic root modulus and field extension | CLOSED (criterion) |
| Positive nonphysical arithmetic defect gap | Main R24 algebraic-integer norm argument | CLOSED (field-specific bound) |
| Individual unimodular place choices need not agree | Reciprocal quartic example; exact Sturm checks; not a ghost counterexample | CLOSED |
| Full coordinate field of inherited d=8 has 32 embeddings, 16 physical and 16 nonphysical | Cyclotomic/quartic disjointness and R22 exact polynomial identities | CLOSED |
| Coprime purity-resolved SIC variance identity and Schmidt rank bound | Main R24, 12 exact CRT regressions (2,190 nonidentity overlaps) | CLOSED |
| Constructive target-purity Schmidt coefficients, exact qubit local sector | Main R24 proof | CLOSED |
| Strict entangling escape from products of exact SICs with one odd factor at least 5 | Main R24 phase/complement averaging, explicit step | CLOSED (factor existence hypotheses) |
| Explicit d=14 trial with 0.322 < V < 0.323 | Exact quotient arithmetic and rational intervals, 392 quartic correlations for product and trial | CLOSED (nonzero residual) |
| All-dimensional common good trace-field place | No uniform simultaneous sign theorem | NOT CLOSED |
| All-dimensional centered-sector zero residual and prime-power construction | No uniform geometric witness | NOT CLOSED |
| Universal WH/general SIC existence | Neither route supplies universal existence | NOT CLOSED |

R23 input digest list 123/123 verified. R22 d=8 and R23 exact scripts rerun in separate copy; prior certificate bytes retained. R24 uses local Python/SymPy; no external solver was necessary or executed. No full historical proof replay or independent certification of the October Stark manuscript is claimed. The d=14 trial is not exact SIC existence.

## R25 — 2026-11-29 (KST): current superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Exact rational trace-signature count of common good real places | Main R25 theorem; six exact place-count regressions | CLOSED (criterion) |
| Square-class character compression and odd-square-relation obstruction | Main R25 proof | CLOSED (criterion; realization still open) |
| Independent d=8 rational signature place count | 63 discriminants, 10 distinct forms including zero; 16 physical embeddings | CLOSED (known dimension) |
| Fourier-resolved qubit purification defect identity | Main R25 theorem; exact regressions in d=6,10,14 (83 Weyl labels) | CLOSED (d=2n, n odd) |
| Complete fixed-marginal commuting-plane test | Main R25 theorem; four exact rational examples | CLOSED (fixed marginal) |
| Exact d=6 flat marginal and orientation certificate | 8 marginal squared overlaps and 27 Pauli diagonal identities | CLOSED (known dimension) |
| Covariance spectral lower bound and incoherent orbit-mixture obstruction | Main R25 analytic proofs | CLOSED (stated scope) |
| Universal good arithmetic place | No all-dimensional ghost with positive signature count established | NOT CLOSED |
| Existence of a flat positive rank-two marginal and compatible commuting plane in every eligible dimension | Fixed-marginal reduction only | NOT CLOSED |
| Unfactored odd and higher prime-power dimensions | Earlier zero-residual existence obligation remains | NOT CLOSED |
| Universal WH/general SIC existence | Universal zero minimum not established | NOT CLOSED |

All 128 R24 input digests matched; the R25 exact driver completed successfully. Historical certificate bytes are retained. No new dimension is claimed exact, and the historical full proof/driver chain and external reciprocity/formalization claims were not independently verified. R25 used local Python/SymPy rational and quotient-ring arithmetic; no external solver was necessary or executed. The signature count is a finite exact criterion and does not prove positivity in every dimension.

## R26 — 2026-12-01 (KST): superseding entries, external theorem provenance

| Proposition | Evidence | Status |
|---|---|---|
| Universal cyclic WH fiducial theorem | Pinned Ozols Lean statements and successful historical CI; external result | CLOSED via external theorem |
| Universal good trace-field place for principal ghosts | Main R26 interface proof using externally proved unit-modulus and algebraicity | CLOSED via external theorem |
| Universal rank-two marginal and compatible commuting plane, d=2n for n odd | Construct from external WH fiducial and R25 identity | CLOSED via external theorem |
| All odd and prime-power dimensions; universal Gram, cubic and intersection zero targets | Main R26 consequences | CLOSED via external theorem |
| Terminating exact algebraic enumeration | Real closed field transfer and exhaustive quotient certificate search | CLOSED via external theorem |
| Deterministic finite-grid entry below every positive threshold | Main R26 bound, no prescribed-seed convergence claimed | CLOSED via external theorem |
| Local exact search regressions | 13 qubit/qutrit quartic equalities, 9 search-witness equalities, 3 negative cases | CLOSED (finite tests) |
| Independent four-geometry-only proof of the universal existence theorem | External reciprocity theorem used, not independently derived | NOT CLOSED |
| Efficient exact all-dimensional coordinates, arbitrary-initial-point convergence, stronger order-three symmetry | No such proof or comprehensive computation supplied | NOT CLOSED |

R25 input hashes 133/133 matched; its exact verifier replay matched the archived certificate. The two historical external GitHub Actions jobs succeeded; no new Lean build or full dependency audit was performed. No new high-dimensional coordinates were computed. Earlier version-specific NOT CLOSED entries record the status at those releases. No priority claim for the external arithmetic existence theorem. No private data uploaded to GitHub.

## R27 — 2026-12-01 (KST): current superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Quadratic/cyclotomic intersection is Q, and a discriminant-switching automorphism fixes every displacement phase | Main R27 ramification and field-extension proof; 509 exact discriminant regressions | CLOSED |
| Exact principal three-factor cyclic symmetry with even-dimensional sign transport | Main R27 proof; 707,125 factor and sign regressions | CLOSED |
| Centered Zauner unitary and explicit all-d Clifford conjugator | Main R27 proof; 255 modular conjugacies, 169,909 Fourier and 16,667 chirp phase checks | CLOSED |
| Universal fixed centered Zauner eigenvector WH-SIC existence | Main R27 theorem imports pinned R26 principal ghost idempotency and sign-switching unit modulus; d=2,3 exact | CLOSED via external theorem |
| All-d Zauner-inversion orbit count and eigenspace size bound | Burnside, Smith form, exact Gauss trace; 79 orbit partitions and 255 trace reductions | CLOSED |
| Projected-grid entrance and symmetry-preserving R23 descent from a replacement seed | Main R27 cap bound and deterministic search proof | CLOSED via external theorem |
| Sector-adapted Gaussian restart bound | Main R27 cap probability; ideal sampling and exact membership; deterministic alternative | CLOSED via external theorem |
| Original normalized gradient convergence from every input without globalization | Computational basis fixed point with positive variance in every d>=2; 255 exact residual regressions | FALSE (counterexample) |
| Independent four-geometry-only proof of principal idempotency/reciprocity and universal existence | Still uses the external arithmetic results | NOT CLOSED |
| Efficient exact coordinate output in arbitrary d; a specific eigenvalue under a preassigned phase normalization; new formal R27 proof | Not proved or executed | NOT CLOSED |

R26 input hashes 141/141 matched; R26 exact certificate independently replayed byte-for-byte in a separate working directory. R27 regression code executed using Python 3.13.5 and SymPy 1.14.0; the count of the listed finite checks/groups is 895,069 (orbit partitions counted per dimension and cyclic factor/phase tests counted per label). No new exact higher-dimensional coordinate calculation or new Lean build is claimed. External theorem provenance and source scope recorded in R27_EXTERNAL_SOURCE_AUDIT.txt. No all-history line-by-line proof replay. Historical NOT CLOSED entries describe earlier releases. The fixed centered Zauner claim does not assert existence in every displaced lift or a prescribed phase-normalized eigenspace. All-dimensional results depend on analytical proofs, not extrapolation from finite checks.

## R28 — 2026-12-02 KST: superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Parity sector gap for nonsquare d+1 and line-sector exclusion | Main R28 exact trace and integer separation proof; 38,023 finite phase checks | CLOSED |
| Exact Zauner multiplicity multiset and normalized labels for 3 not dividing d | Main R28 Gauss-trace proof; 507 admissible triples | CLOSED |
| Arbitrary nonempty prescribed-eigenvalue occupancy | Exact d=3 i-eigenline is a displacement eigenstate, not SIC | FALSE |
| Third-root-independent quadratic sign switch | Main R28 ramification proof | CLOSED |
| Paired nonreal principal sectors for 3 not dividing d; d=4,5 occupancy as stated | Main R28 imported principal ghost theorem plus proved sector bridge | CLOSED via external theorem, stated scope |
| Coefficient-bounded exact modular NTT/CRT checker | Main R28 analytical proof; 3 known SICs and invalid input exact cross-check | CLOSED |
| New public d=64 rounded rational coordinate variance | 4,096 quartic rows, 9 primes, direct integer cross-check; strictly positive rational variance | CLOSED (near-SIC only) |
| Uniform specified phase-normalized sector existence (e.g. largest sector) | Not implied by external principal theorem without an additional sector argument | NOT CLOSED |
| Independent four-tool proof of universal existence | Principal ghost idempotency and reciprocity still imported | NOT CLOSED |
| Efficient universal exact coordinate discovery and new formalization | Not proved; no independent new exact high-dimensional witness or Lean build | NOT CLOSED |

R27 input hashes 149/149 matched. Local Python/SymPy exact replay executed. The public source for the d=64 data and its license attribution are included. External published claims and prior CI are not claimed as our own executions; no exact SICX verification performed. Historical artifacts retained. No full historical line-by-line audit.

## R29 — 2026-12-03 KST: superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Exact finite coordinate search, degree bound 9^(2d-2), explicit height and candidate-count bounds | R29 perturbation and multiplication-matrix proof, no existence premise for decision theorem | CLOSED (fixed-dimensional yes/no algorithm) |
| General algorithm exact qubit replay | Full quotient dimension 81, two degree-13 square-free eliminants, first candidate exact | CLOSED (d=2 execution) |
| Fixed-displacement subgroup rank and variance gap | Gram trace proof, 211 exact fixed labels in d=2..128 | CLOSED |
| Known d=9 exact WH SIC | Ten reduced group Fourier equations, exact root/positivity/normalization, centered Zauner eigenray and disjoint 80-label orbit coverage | CLOSED (published solution re-certified) |
| Bell measurement one-shot minimal dilation dimension and calibration | Analytic amplitude proof, logical circuit blueprint, 11,439 label routes and 11,439 character-sum checks | CLOSED (ideal logical architecture) |
| General all-dimensional affirmative decision | Imported R26 principal theorem, not inferred from finite search or finite checks | CLOSED via external theorem |
| Independent four-tool universal existence | No proof of all-dimensional positivity without external arithmetic theorem | NOT CLOSED |
| Practical efficient exact discovery, universal largest-sector occupancy | No uniform efficient complexity or universal specified-sector argument | NOT CLOSED |

All 159 R28 digests verified. Exact code uses local Python 3.13.5 and SymPy 1.14.0; no new external specialized solver or Lean execution. The optional direct standard-basis d9 script was stopped after four rows (36 squared overlaps including identity); the complete fast exact Fourier certificate does not require the optional replay. All archived historical certificate bytes remain unchanged; full historical chain was not rerun. No physical hardware, detector efficiency or experimental data claimed. External existence theorem and CI provenance retained without new priority claim. The external literature status is not unanimous: https://lefttosolve.com/status lists the Palomar proof as settled, while https://openquantumproblems.com/p/N1 reports claimed solved. These catalogs are not new independent builds.

## R30 — 2026-12-03 KST: superseding entries

| Proposition | Evidence | Status |
|---|---|---|
| Exact infinitesimal Hermite yes/no decision for WH-SIC | R30 trace-pairing proof over ordered Q(t); three signatures, including nonreduced factors | CLOSED (decision, not affirmative existence) |
| Common coordinate field degree at most 9^(2d-2) | Multiplication characteristic polynomial for a primitive linear form | CLOSED (witness degree bound if existence holds) |
| Exact sector decision and relative degree 9^(2r-2) | Algebraic basis and r projective charts | CLOSED (criterion) |
| Prefix-filtered coordinate output | Trace-sign indicator expansion and at most nD interval trials; algorithm proved but not implemented generally | CLOSED (mathematical algorithm) |
| Square-dimensional sparse Zauner eigenbasis | Finite Fourier derivation, 18,495 integer phase checks | CLOSED |
| Known d=9 SIC in largest sector | 81-entry cyclotomic matrix reconstruction, eight occupied phases, exact projection rank 4 | CLOSED (known witness) |
| Reduced qubit and small-system trace tests | 6 cases, 24 exact trace forms, 3 sign/inertia edge tests, 4 qubit quartics | CLOSED (finite tests) |
| Universal affirmative WH existence | R26 pinned external theorem and historical CI evidence; no new build | CLOSED via external theorem |
| Independent universal positivity N_d>0 | No uniform proof from the trace criterion | NOT CLOSED |
| Universal maximal Zauner sector occupancy; practical all-dimensional exact computation | No uniform witness or polynomial bit-complexity bound | NOT CLOSED |

All 175 R29 manifest entries matched. Python 3.13.5/SymPy 1.14.0 exact local runs; no Deepnote, GitHub solver execution, new Lean build or physical experiment. R30 does not re-execute the entire historical verification chain. The full 81-dimensional qubit trace decision was not run; the R30 qubit run is the exact one-variable reduction. The nine-dimensional SIC property uses the inherited R29 certificate; R30 checks its sector, not all direct overlaps. The R29 Bell circuit blueprint is preserved. No external literature priority claim.

## R31 — 2026-12-12 KST (superseding scope)

| Proposition | Evidence | Status |
|---|---|---|
| Degree-eight coercive deformation, quotient dimension 7^(2d-2) | Leading resultant and projective Bezout theorem | CLOSED |
| Generic integer tilt separating all critical values | Characteristic-zero generic separability and differentiation argument | CLOSED (decision theorem) |
| Single real-root decision and common-field degree reduction | Ordered real closure, bounded standard part, Vandermonde extraction | CLOSED (decision/extraction theorem) |
| Full qubit 49-dimensional quotient at t=1 mod 101 | Exact modular characteristic polynomial squarefree | CLOSED (specialization only) |
| Split Zauner permutation basis for eligible odd d | CRT, Hensel, explicit Clifford conjugacy; 138 roots over 59 moduli | CLOSED |
| Inherited d=7 maximal-sector SIC | 49 exact quartics, permutation invariance | CLOSED |
| Inherited four cyclic d=8 smaller-sector SICs | 256 quartics, 32 eigenvector components, exact sector trace | CLOSED |
| Every Zauner SIC is in a largest eigenspace | d=8 exact counterexamples | FALSE |
| Independent all-d affirmative real-root decision | No universal witness established | NOT CLOSED |
| Existence in a maximal sector in every dimension | Split representation and finite certificates only | NOT CLOSED |
| Practical exact all-dimensional discovery | Degree/operation reduction, no runtime guarantee | NOT CLOSED |
| All-d cyclic WH existence | Inherited R26 external theorem; not independently re-proved | CLOSED via external theorem |

186 R30 manifest entries matched. Local exact finite tests passed, including four smaller-degree ordered-field examples. Initial degree-eight ordered-field regression exceeded execution limit; see logs. No new external solver, Lean build, or hardware claim. New 59/71/83/89 external preprint reviewed; certificate archive not acquired or replayed. All prior substantive sources, certificates and blueprint retained. This release does not assert a new SIC dimension or a novel universal existence proof.

## R32 — 2026-12-13 KST (superseding scope)

| Proposition | Evidence | Status |
|---|---|---|
| Finite rational decision replacing infinitesimal | R23 normalized gap + R31 generic specialization + explicit coercive budget proof | CLOSED (decision theorem) |
| Complete rational qubit critical quotient | Degree 49, exact squarefree polynomial, strict real-root sign bracket, independently proved gap 3/4 | CLOSED (finite exact existence certificate) |
| Odd-dimensional center-relative twirl identity | Exact matrix-unit Fourier proof | CLOSED |
| Zauner-resolved two-copy rank-free feasibility | Gauss traces, parity multiplicities, explicit orthogonal pairing, all odd d>=5 | CLOSED (relaxation ONLY) |
| Exact relaxed eigenbases in dimensions 5,7,9,11 | Cyclotomic projector columns and denominator-free Gram-Schmidt, stored coordinates and norms | CLOSED (relaxation ONLY) |
| Every odd d admits tensor-square satisfying uniform relative marginal | Nonlinear rank-one and one-copy sector restrictions not solved | NOT CLOSED |
| Independent all-d affirmative real-root decision | No universal witness | NOT CLOSED |
| Existence in a maximal one-copy Zauner sector in every d | Relaxed two-copy existence is insufficient | NOT CLOSED |
| Practical exact all-d discovery | Rational finite decision avoids Q(t) but huge gap bits and exponential algebra persist | NOT CLOSED |
| All-d WH existence | Inherited R26 external-theorem result and historical pinned CI, no fresh Lean build | CLOSED via external theorem (provenance retained) |

R31 input manifest 194/194 entries checked. Local exact verification passed after fixing a rational-number type error (preserved log). 49-dimensional rational qubit quotient, 100 exact Gauss-trace checks, 103495 phase equalities, and four explicit relaxed eigenbasis constructions. No new single-copy dimension certified, no external solver, no new independent formal proof of the arithmetic theorem. All previous substantive files retained, R29 Bell blueprint unchanged. New theorems independently derived from prior stated results and standard math; no priority claim relative to all existing literature.
