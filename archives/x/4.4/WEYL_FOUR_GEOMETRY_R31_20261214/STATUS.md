# STATUS — Weyl Four-Geometry R20 (cumulative)

**Date:** 2026-11-25 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Master manuscript:** `paper.pdf` (English, 95 A4 portrait pages) + `paper.tex`, cumulative R1–R20.  
**Original Hamiltonian:** unchanged two-orbital Weyl lattice `H(k)=t[sin(kx) sigma_x+sin(ky) sigma_y+(cos(kx)+cos(ky)+cos(kz)-2)sigma_z]` and corresponding hopping norms `t,t,t/2` (lattice spacing set to 1 only in code).

## R15 exact theorem ledger

| ID | Local proof interface | Precise conclusion | Status |
|---|---|---|---|
| R15-L1 | Conjugation by positive diagonal site weight; exact Hermitian part `-i H_uv sinh(f_u-f_v)/hbar`; block Schur + Gronwall | Weight-propagator norm `<= exp(A_f T/hbar)` for finite open graph and piecewise continuous onsite / Peierls fields | **CLOSED** |
| R15-T1 | Signed directional weight, original hopping row norms `2t,2t,t` | Offsite matrix element bound with exponent `2t sinh(kx)+2t sinh(ky)+t sinh(kz)` | **CLOSED** |
| R15-T2 | State-norm exponential Markov and one-dimensional convex optimization `cosh k=Lhbar/(tT)` | Exact specified two-sided longitudinal Chernoff light-cone bound for `L>tT/hbar` | **CLOSED** |
| R15-T3 | `f(x)=k d1(x,S0)`, distance 1-Lipschitz, crossing norm `<=5t`, Duhamel | Whole-initial-subspace cutoff certificate `exp(-kR) expm1((5tT/hbar)sinh(k))/sinh(k)` | **CLOSED** |
| R15-C1 | Trace-ideal decomposition of `U gamma U* - V gamma V*` | `trace_norm <=2 n epsilon` for any positive initial one-particle density supported inside S0 | **CLOSED** |
| R15-C2 | Trace duality and longitudinal current bond-norm ledger `||Jz||<=eat/hbar` | Finite-time quasi-free / finite-n Slater longitudinal current error `<=2n(eat/hbar)epsilon` | **CLOSED** |
| R15-N1 | Hermitian exact matrix diagonalization of weighted generator at four flux/disorder configurations | 4/4 PASS | **PASS** |
| R15-N2 | Independent two-segment time-dependent Peierls+onsite matrix-exponential propagation, R=2/3, both orbitals, mixed density and current | 8/8 PASS | **PASS** |
| R15-PDF | Full-page A4 size; PDF span boundaries; LaTeX final build no undefined refs/overfull | 77/77 A4; no out-of-page text spans; no compile warnings on final log | **PASS** |
| R15-HASH | Compare all R14 scientific source/data/figures and references against original R14 ZIP bytes | 95/95 unchanged | **PASS** |

## Numerical values (t=a=hbar=e=1)

- `R=3`, `T=0.14`, explicit `kappa=2.43`: old R14 bound `0.289651020`, R15 bound `0.006134534`, improvement `47.216`.
- Example exact state-vector error at flux `pi/2`, Gaussian `sigma=2`: `5.2170893045e-05`.
- R=2 and R=3 tested in four Gaussian strength / Peierls configurations; the second time interval changes both onsite term and the Peierls phase.
- Minimum improvement across the eight cases: `13.48`; maximum: `47.22`. This compares **upper bounds**, not physical device efficiency.
- Largest observed state-vector truncation error among 8 cases: `1.3485342771e-03`; all below new theorem bounds.

## Exact scope and unsupplied handoffs

- R15 estimates are finite-time **finite-open-domain** theorems; ordinary Cartesian distances must not be applied across a wrapped or Möbius seam without redefining a graph-Lipschitz weight.
- The single-particle uniform-causality theorem needs no Gaussian or localization condition; its constants are independent of disorder magnitude and of magnetic phase. The initial fermionic density must be supported on a finite subspace `S0` for the trace-norm/current simulation certificate.
- The finite-`n` current handoff is not a proof of a thermodynamic filled-sea Kubo dc limit, a universal nonzero metallic conductivity, or an unrestricted local chiral anomaly.
- Scientific files inherited from R1–R14 are **preserved byte-for-byte**, but R15 does not claim a fresh independent re-proof of every earlier result.
- Reproduction code uses floating-point finite matrices as an **independent test**; proof of R15 statements is analytical and presented in `paper.tex`.


## R16 (2026-11-22 KST)
CLOSED: volume-independent finite-time local-observable truncation bound for any 0<=gamma<=I; local compressed Peierls-current corollary. Uses R15 cutoff and backward propagator. Does not assert infinite-time dc or general magnetoresistance.

## R17 (2026-11-24 KST)
CLOSED: finite-positive-temperature local thermal initialization and independently initialized finite-time local response, with nested buffers. Four original two-orbital lattice tests each for thermal and driven bounds passed (floating point, not interval certification). No zero-temperature or metallic dc claim. Prior results inherited, not independently re-proved.


## R18 — simultaneous zero-temperature, weak-disorder and axial handoffs (2026-11-24 KST)

| ID | Exact local theorem / domain | Status |
|---|---|---|
| R18-L1 | Conditional rank-two Gaussian spectral averaging, local sharp-projector thermal error `4 rho_* tau ln 2` per site | CLOSED |
| R18-L2 | Independently initialized zero-temperature local observations at arbitrary fixed sigma>0: expectation bound with nested buffers | CLOSED |
| R18-T1 | Sharp-projection thermodynamic Kubo at Im z>0; positive zero-temperature optical measure and open-boundary identification, all sigma>0 | CLOSED |
| R18-L3 | Direct deleted-site eigenvector averaging: energy-window product `2 rho_* |I| lambda^d`, EFC `8 rho_* |I| lambda^d`; all-energy tail and degeneracy-safe basis sum | CLOSED |
| R18-T2 | Quadratic zero-temperature infrared optical mass and vanishing ordered Abel dc in the strict R13 contraction region | CLOSED |
| R18-T3 | Clean magnetic crossing slope bound and exact positive zero-temperature Drude atom | CLOSED |
| R18-T4 | Finite-broadening disorder comparison, positive lower bound when explicit error is smaller than clean Drude coefficient; joint sigma/t=o((hbar eta/t)^3) limit | CLOSED (specified joint limit) |
| R18-A1 | Full-3D Gaussian node-window excitation density at fixed small phase excursion, thermodynamic-first weak-disorder/adiabatic joint limit sigma T/hbar -> 0 | CLOSED (specified joint limit) |
| R18-O1 | Fixed positive weak disorder: finite strictly positive dc limit / no Drude atom | OPEN: need infrared optical mass asymptotics or direct fixed-sigma Abel limit |
| R18-O2 | Fixed positive disorder, long-time axial response and dissipative magnetoconductivity at general fields | OPEN: joint limit does not control sigma*T at fixed sigma; exact axial observable and relaxation limits remain distinct |
| R18-N1 | 1024 clean transverse points: determinant, slope, trace and root; four thermal integrals and four geometric sums | PASS |
| R18-N2 | Four full-3D open-box configurations: deleted resolvent, overlap, Kubo, optical variance, Duhamel and bounded observable | PASS |
| R18-N3 | Twelve actual 8x8 clean crossing ODE integrations, both orientations and two times | PASS |
| R18-PDF | 86 A4 portrait pages; no overfull boxes, undefined refs or out-of-page text spans; final R18 pages and ledger rendered | PASS |
| R18-HASH | 103 inherited scientific/support files byte-identical to authoritative R17 ZIP (only paper and package metadata revised) | PASS |

### R18 exact scope and correction record
- R11-R13 previously described the matrix-valued FMM-to-EFC result through an external theorem. The published Elgart–Shamis–Sodin (2014), Sec. 4, uses spectral-function correlators, rather than the exact individual-eigenvector sum. R18 now proves the required eigenvector sum directly by conditional local spectral averaging of the deleted-site resolvent ratio; no assumption of simple spectrum or translation-invariant hopping enters that argument. Earlier R11–R13 text is revised to use this direct interface. The threshold is the exact strict contraction condition lambda_s<1, not a mobility edge. No circular dependency on R11's EFC lemma.
- All temperatures in the zero-T handoff use tau=k_B*T_phys, while T is drive duration. Nonzero Gaussian variance is required for the uniform spectral averaging bound. The clean model has a separate exact band proof.
- Numerical clean Drude grid quadrature 0.0442557766 is not an interval-certified integral; rigorous analytic lower bound is 0.0003285310901 in normalized units. The clean ODE excess count also follows from endpoint ranks; the independently measured opposite-excitation leakage is included in the JSON. Floating-point calculations check finite identities and are not a proof of thermodynamic transport.
- Fixed positive sigma metallic dc and fixed-disorder long-time chiral anomaly are not claimed closed. No experimental measurement or relaxation-time model is asserted.
- Inherited scientific files are preserved byte-for-byte; this pass is not a new exhaustive reproof of every earlier theorem.


## R19 — fixed-disorder absorption, dc equivalence and axial hold (2026-11-25 KST)

| ID | Exact local interface and domain | Status |
|---|---|---|
| R19-L1 | Gaussian expected squared overlap bound per deterministic clean eigenvector, integrated by layer cake against R18 clean spectral measure | CLOSED |
| R19-T1 | Improved joint clean Drude restoration: sigma/t=o((hbar*eta/t)^2), thermodynamic first | CLOSED (joint limit) |
| R19-T2 | At every sigma>0, fixed two-site core plus ten-site Gaussian shell event; projected current >= t/4; positive closed-band thermodynamic optical mass >= c_A^2*t*p/(48*a^3) | CLOSED |
| R19-T3 | Strictly positive Abel conductivity at every eta>0, all fixed sigma>0; explicit rare-event lower bound | CLOSED (finite broadening) |
| R19-T4 | Finite Abel dc limit iff infrared mass slope L/pi iff time-averaged unit-field linear step limit L; all finite positive measures | CLOSED (equivalence, not proof of positive L) |
| R19-T5 | Localized-sector averaged step bound O(log(T)/T), ballistic extraction D(T)/T -> mu({0}) | CLOSED |
| R19-A1 | At fixed sigma and finite ramp, thermodynamic-first static hold Cesaro limit T(W Pi X), with exact Liouville spectral error bound | CLOSED (hold average, not infinitely slow ramp) |
| R19-A2 | Finite-torus independent preparation Gaussian double-commutator identity | CLOSED (finite volume, independently prepared initial excess) |
| R19-N1 | Six forced core/shell cases, four energy-resolved projection ledgers, seven scalar kernels, nine finite driven hold means | 26/26 PASS |
| R19-O1 | Fixed positive weak disorder: L exists and is strictly positive and finite | OPEN: prove positive finite infrared slope or equivalent averaged step limit |
| R19-O2 | Fixed positive disorder: infinitely slow ramp axial coefficient; ordinary pointwise long-time relaxation; dissipative magnetoconductivity | OPEN: control ramp and stationary Liouville projection and/or nonstationary spectral behavior |
| R19-PDF | 90 A4 pages; final pdflatex log no overfull or undefined references; all extracted text within page; new pages rendered | PASS |
| R19-HASH | 105/105 R18 scientific/support files preserved; exact ZIP byte comparison | PASS |

### Scope and verification distinctions
- The R19 projector bound improves R18's exponent by using the exact Gaussian variance per clean eigenvector; the R18 Duhamel term is unchanged. This yields the joint scaling only, not a positive fixed-disorder dc coefficient.
- The dimer event is a rigorous sufficient event under the same unbounded iid Gaussian law, with strictly positive but possibly extremely small probability. Numerical tests force the event; they are not estimates of its occurrence rate. The analytic lower bound is at finite frequencies separated from zero. It does not imply positive dc.
- The dc equivalence is an exact measure-theoretic result, not a claim that any one of its conditions with L>0 holds for the fixed weak-disorder model. The linear step observable uses infinitesimal-field linear response, not nonlinear heating or finite-amplitude steady state.
- The axial hold theorem concerns a finite specified ramp followed by static evolution, and the Cesaro average. The projection Pi is onto the invariant subspace of the trace-space Liouville group. It does not give a fixed-disorder infinitely slow ramp anomaly coefficient or an ordinary long-time limit. The finite-volume double-commutator remark is only for independently prepared excess, not the disorder-correlated driven X.
- The preceding R1–R18 scientific files are preserved, not exhaustively re-proved in this pass. All numerical checks are floating-point consistency tests; the new claims rely on the analytic proofs. No measured data or phenomenological collision rate has been supplied.


## R20 — arbitrary positive-frequency absorption and localized ramp (2026-11-25 KST)

| ID | Exact theorem/interface | Status |
|---|---|---|
| R20-T1 | Three-site tunable core with eigenvalues +/-b, explicit fourteen-site shell event and deterministic projected current >= b | CLOSED |
| R20-T2 | All sigma>0: positive thermodynamic optical mass in [3b/(2hbar),5b/(2hbar)] for 0<b<=t/8; no positive optical gap at zero | CLOSED |
| R20-L1 | R18 strict contraction: two L2 trace gauge derivatives of Fermi projection from exponential kernel bound | CLOSED |
| R20-L2 | Off-diagonal occupation blocks, zero Liouville atom, domain identity L D=-[K,P]/hbar | CLOSED |
| R20-L3 | Optical--Liouville measure identity away from zero via bounded commutator and thermodynamic convergence; m_D([-r,r])<=Ar | CLOSED |
| R20-A1 | Regularized resolvent commutator and time integration: fixed-sigma localized linear-ramp trace-L2 convergence with explicit bound O(T^(-1/5)) | CLOSED |
| R20-A2 | Vanishing bounded axial excess uniformly over subsequent static holds in the same localized sector | CLOSED |
| R20-O1 | Fixed positive weak disorder: positive finite dc coefficient and infrared slope | OPEN |
| R20-O2 | Fixed positive disorder outside proven localized sector: delocalized adiabatic axial coefficient and general dissipative magnetoconductivity | OPEN |
| R20-N1 | Four forced trimer tests, four optical--Liouville commutator ledgers, twelve exact open-box linear ramps, four scalar integrals | 24/24 PASS |
| R20-PDF | 95 A4 portrait pages, no final LaTeX warnings or out-of-page extracted text; new pages 89--95 rendered | PASS |
| R20-HASH | All 107 inherited scientific/support files unchanged from R19 ZIP, excluding revised master and metadata | PASS |

### Scope and decisions
- The new trimer scale b, potential-window width and shell threshold define a sufficient event of the original Gaussian law, not a physical change of Hamiltonian or new disorder assumption. Its probability can be very small. The bound is not a linear infrared lower bound.
- The ramp is explicitly linear, with fixed phase excursion, zero Fermi energy, thermodynamic first, strict R18 contraction. No spectral gap, nondegeneracy, or phenomenological relaxation time is assumed. A finite Möbius or solid-torus flux loop is not identified with the infinite-bulk gauge transformation.
- The R18--R19 localized results are inherited as named lemmas; R20 does not constitute an exhaustive fresh reproof of all earlier sections.
- The rotating-frame finite-box tests use their exact finite spectral residual. They do not test or certify the thermodynamic convergence rate numerically.
- No experimental data, efficiency claim, or fixed weak-disorder metallic closure is asserted.


## R21 — fixed-disorder Drude/adiabatic bridge (2026-11-27 KST)

| ID | Exact local theorem or interface | Status |
|---|---|---|
| R21-L1 | Smooth energy regularizer, expected trace-L1 sharp preparation error, two gauge derivatives for unbounded Gaussian onsite H | CLOSED |
| R21-T1 | Joint left/right current spectral measure, divided-difference optical measure, sum rule and weak sharp limit | CLOSED |
| R21-A1 | At every fixed sigma>0, limsup sharp trace-L1 ramp excess <= abs(Phi)*sqrt(4*a^3*rho_*m_sigma/c_A^2) | CLOSED (unconditional inequality) |
| R21-A2 | Zero sharp Drude atom implies zero sharp ramp excess and zero bounded node-window excess uniformly in subsequent holds, without localization | CLOSED (proved implication) |
| R21-A3 | Bounded sharp Abel response implies O((t*T/hbar)^(-1/17)) ramp error; finite positive or zero dc therefore implies axial excess zero | CLOSED (proved implication) |
| R21-O1 | Fixed weak sigma>0: existence of a positive finite infrared mass slope, hence positive finite Abel dc | OPEN: no such slope or matching lower and upper estimates derived |
| R21-O2 | Unconditional zero-temperature Drude-atom extinction at every positive weak sigma | OPEN: sufficient for the specified axial limit, not established by R21 |
| R21-N1 | Four original 3D open-box identity groups, twelve exact rotating-frame ramp checks, four clean magnetic Bloch diagonal checks, profile normalization, rational powers | 22/22 PASS |
| R21-HASH | R20 scientific/support files preserved byte for byte | 109/109 PASS |
| R21-PDF | 98 A4 portrait pages, no overfull or unresolved-reference warnings, no extracted out-of-page text, new pages visually rendered | PASS |

Scope: the auxiliary smooth energy occupation is removed at the end; no fictitious change of the disorder distribution, hopping, or physical initial density. The fixed-disorder final node-window excess is not a local anomaly-source Ward identity or a steady driven open-system transport coefficient. The thermodynamic limit precedes the ramp, and the R18 joint weak-disorder/adiabatic coefficient is not replaced. The trace-norm inequality and the implication are new; the fixed-weak-disorder positive dc claim is not proven. Inherited scientific/support files are preserved but not independently re-proved in their entirety. All numeric checks are finite floating-point tests except the rational exponent ledger; none proves an infrared thermodynamic limit. The finite-box tests use actual sample spectral-window ranks rather than applying an expected Gaussian bound to a single realization.

## R22 — fixed-broadening certification and dyadic axial refinement (2026-11-27 KST)

| ID | Local theorem / exact domain | Status |
|---|---|---|
| R22-L1 | Trace-norm bond-cut comparison for the expected sharp Fermi projector; explicit rank-two Gaussian smoothing bound | CLOSED |
| R22-T1 | For every fixed sigma>0 and eta>0, deterministic bound on the difference between bulk Abel response and expected open-cube response | CLOSED |
| R22-T2 | Hoeffding sampling certificate for independent cubes; deterministic range from optical sum rule | CLOSED |
| R22-T3 | Joint sample/volume/broadening protocol with almost-sure O(1/k) absolute dimensionless error, Drude extraction and equivalence of finite positive dc to convergence of sample means | CLOSED (protocol, not computed limiting coefficient) |
| R22-A1 | Dyadic spectral-shell residual bound with Gaussian left spectral support and divided differences; no localization assumption | CLOSED |
| R22-A2 | Infrared mass O(r^alpha), 0<alpha<=1, implies sharp ramp rate O(theta^(-alpha/(5 alpha+6)) log theta), uniform in static holds | CLOSED (conditional on mass bound) |
| R22-A3 | Bounded Abel response implies O(theta^(-1/11) log theta), improving R21 | CLOSED (conditional) |
| R22-O1 | Fixed positive weak disorder: positive finite infrared slope (equivalently finite positive Abel dc) | OPEN |
| R22-O2 | Unconditional Drude atom extinction and sharp adiabatic limit in the remaining nonlocalized domain | OPEN; R21/R22 implications do not establish their premises |
| R22-N1 | Independent 12 finite-block response tests, 12 shell tests, 3 exact rational exponent balances, 3 scalar examples and Fourier-constant test | 31/31 PASS |
| R22-PDF | A4 portrait: inherited main 98 pages, R22 supplement 3 pages; final pages rendered; all pages checked for out-of-page text; no overfull/undefined-reference warnings | PASS |
| R22-HASH | Original R21 ZIP checksum verified; 111 scientific/support files preserved byte-for-byte | PASS |

### Scope, assumptions, and limitations
- R22 uses the original sigma>0 iid Gaussian two-orbital Hamiltonian and R18/R21 analytic interfaces. No modification to the hopping, chemical potential, magnetic flux, or boundary topology is made. Magnetic bulk/open-tile comparison uses L divisible by four. A finite toroidal seam is not gauged away.
- The expectation estimate uses spectral averaging, not a claim that every sample obeys the expected projector bound. Finite tests use observed trace norms and spectral ranks; probability certificates are analytic. The very large diagonal-limit protocol has NOT been executed. No dc value, disorder threshold for a metal, or experimental datum was fabricated.
- Abstract positive-measure examples explain why strict low-frequency absorption does not settle the slope. They are not claimed to be spectral measures of this model. The fixed-weak-disorder transport question remains unresolved.
- A separate R22 supplement follows the existing main reference list to preserve the under-100-page main text. Earlier results are inherited, not newly re-proved in their entirety. Finite matrix checks use local NumPy/SciPy; no external solver or Deepnote workspace run was required.

## R23 — logarithmic boundary error and deterministic moment-residual certificates (2026-11-29 KST)

| ID | Local theorem / exact domain | Status |
|---|---|---|
| R23-T1 | Gaussian rank-two resolvent averaging on directed cut bonds; expected normalized trace-1 sharp-projector error bounded by B_L^log=O(log(L)/L) at every fixed sigma>0 | CLOSED |
| R23-T2 | Replacement of R22 preparation bound; L_k=4k^4 and N_k=ceil(8k^4 log(k+1)) produce almost-sure O(1/k) dimensionless response error | CLOSED (convergent protocol, not executed infinite sequence) |
| R23-L1 | Closed magnetic lattice word traces, exact independent Gaussian moments, finite trace-power and Liouville moment bounds | CLOSED |
| R23-T3 | Sharp preparation polynomial approximation and Liouville resolvent residual certificate, arbitrarily accurate at every fixed positive b | CLOSED (a posteriori estimate and existence of convergent trials) |
| R23-T4 | Deterministic quantified sharp Drude upper-bound criterion and finite positive dc sequence criterion | CLOSED (equivalences, not satisfaction of infrared criteria) |
| R23-T5 | Invariant-current projection norm equals infimum of explicit local polynomial corrector residuals; zero infimum implies sharp axial convergence | CLOSED (conditional axial consequence) |
| R23-T6 | Exact bulk current moments M0=1, M2=4+2(sigma/t)^2, M4=104+(83/2)(sigma/t)^2+12(sigma/t)^4, degree-one corrector and resolvent upper bounds | CLOSED |
| R23-O1 | Fixed weak positive Gaussian disorder: existence, strict positivity and finiteness of infrared slope | OPEN |
| R23-O2 | Unconditional sharp Drude atom extinction and invariant-current zero criterion in the remaining nonlocalized sector | OPEN |
| R23-N1 | Exact Gaussian integer/Fraction moment groups (4); finite-matrix resolvent/preparation/optical identities (9); scalar endpoint checks (9); block and sampling schedule checks (5) | 27/27 PASS |
| R23-PDF | 105 A4 portrait pages; first 101 pages' extracted text identical to R22; new pages visually inspected; no out-of-page text, overfull boxes or unresolved references | PASS |
| R23-HASH | R22 ZIP checksum and internal manifest verified; 113/113 inherited scientific/support files preserved byte for byte | PASS |

Scope and decisions:
- R23 is appended as a four-page supplement to preserve the original 98-page main paper and the three-page R22 supplement. The same hopping, magnetic flux, iid disorder and sharp Fermi energy are retained.
- The new logarithmic error estimate is in expectation, not a realization-wise guarantee. The new sample size is asymptotically smaller than R22, but can be larger at small k. No enormous block/sampling sequence was executed; the result is a mathematical complexity-in-volume comparison only.
- Polynomial certificates are deterministic at fixed b. The low-order exact bulk moments and trial residuals were computed, but the high-degree small-b sequence needed to establish a fixed weak-disorder transport limit has not been executed. No interval-arithmetic numerical certificate for the full sharp dc value is claimed. Finite floating-point checks use observed finite sample spectral data, not expected Gaussian bounds applied to individual samples.
- The unweighted invariant-current projection J is distinct from the sharp zero-temperature optical atom. Zero J suffices for the specified axial ramp limit via R21, but does not by itself eliminate possible accumulation of smooth optical measures at zero. At sigma/t=1/4 the degree-one corrector upper bound on ||J||_2^2 is 1912/2275, not zero. The degree-one squared resolvent residual at b=1/4 is 252384/305587; these do not prove infrared extinction.
- The two fixed-weak-disorder limit questions remain open. The four geometric roles are preserved, without treating topology as a proof of metallic diffusion. R1--R22 are retained rather than independently re-proved wholesale. The R23 analytic proofs and exact rational moment enumeration required no external solver; local finite-matrix consistency checks use NumPy/SciPy. No Deepnote run or external simulation is claimed.

## R24 — exact Hermite moments, optimal polynomial residuals, and energy-integrated ballistic identities (2026-11-30 KST)

| ID | Local theorem or verification | Status |
|---|---|---|
| R24-L1 | Gaussian-integer finite Hermite kernel recursion and exact moment formula at arbitrary finite order | CLOSED |
| R24-N1 | Current moments M0 through M12 evaluated exactly; highest-power coefficient at all seven evaluated orders verified | PASS |
| R24-T1 | Positive definite moment Gram matrices at every s>0, strictly positive finite-order residuals, exact monotone convergence to invariant-current projection norm | CLOSED (limit identified, value not determined in weak-disorder sector) |
| R24-T2 | Exact chemical-potential-weighted optical-measure identity for every Borel frequency set, including zero frequency | CLOSED |
| R24-T3 | Energy-integrated Drude mass equals half the squared invariant-current norm; density identification almost everywhere in chemical potential | CLOSED |
| R24-T4 | Energy-integrated Abel/step response, ballistic mean-squared-displacement identity and finite-moment infrared upper bounds | CLOSED |
| R24-N2 | Independent exact pointwise binomial commutator checks (56) and scalar quadrature/kernel checks (8) | 64/64 PASS |
| R24-O1 | Positive finite dc slope for the original fixed weak disorder at chemical potential zero | OPEN |
| R24-O2 | Invariant-current projection extinction at fixed weak disorder | OPEN |
| R24-O3 | Unconditional sharp Drude atom extinction at chemical potential zero | OPEN (almost-everywhere energy identity is not a pointwise theorem) |
| R24-PDF | 109 A4 portrait pages, 105 inherited normalized page texts identical, 4 new pages rendered, zero overfull and undefined-reference warnings, no text beyond page boundaries | PASS |
| R24-HASH | Original R23 ZIP SHA-256 and manifest verified; every inherited file except updated paper, README, STATUS and manifest preserved byte-for-byte | PASS |

Scope and limitations: Original independent scalar Gaussian disorder, magnetic flux pi/2, two-orbital hopping and thermodynamic-first convention are unchanged. The additional chemical-potential family is used for an exact integrated identity, not to change the original target at zero. Exact finite polynomial upper bounds remain strictly positive; they are not positive lower bounds on the ballistic projection. The integrated identity proves equivalence of J=0 with Drude extinction for almost every chemical potential, not extinction at a prescribed exceptional point. No weak-disorder metallic dc value, infinite polynomial limit, or simulation of the enormous R23 sample protocol is claimed. The original 98-page main paper and R22--R23 supplements are retained; this revision appends a four-page English supplement. All local arithmetic was executed in the container, with exact Python integers/Fraction for the moments and pointwise kernel comparison; SciPy scalar checks are floating point. No external professional solver was required, and no GitHub repository or Actions job was used. No unpublished research was uploaded externally. Earlier proofs are inherited rather than comprehensively re-proved.

## R25 — double-shell resonance, noncommuting correctors and pointwise joint-energy criterion (2026-12-01 KST)

| ID | Local result | Status |
|---|---|---|
| R25-T1 | Two-layer cluster Schur-inertia proof and exterior-independent residual O(b^2) with shell height O(1/b) | CLOSED |
| R25-T2 | Positive thermodynamic optical mass >= (2b/1715) p_b^(2) >= c_s b exp(-C_s/b^2) | CLOSED (rare-event sufficient lower bound, not a linear infrared slope) |
| R25-T3 | Noncommuting C0/CV corrector trial hierarchy and monotone convergence to the invariant-current projection norm | CLOSED (limit identified, zero value not proved) |
| R25-T4 | Pointwise joint-energy square-mass bound implies sharp infrared bound and no atom | CLOSED (implication, premise not established at fixed weak disorder) |
| R25-T5 | Full local continuous joint current density at (0,0) gives dimensionless dc = pi F(0,0) and no sharp atom | CLOSED (implication, density and positivity not proved) |
| R25-N1 | Four forced double-shell finite-cluster cases; computed eigensolver residual included in the projection check | 4/4 PASS (floating-point checks only) |
| R25-N2 | Four rational combined minimizations: inherited R24 equality, exact Gram pivot, reconstructed residual and normal equations | 4/4 PASS |
| R25-O1 | Finite positive fixed weak-disorder sharp dc coefficient at mu=0 | OPEN |
| R25-O2 | Global unweighted invariant current extinction at fixed weak disorder | OPEN |
| R25-O3 | Unconditional sharp Drude extinction at mu=0, and associated sharp slow-ramp excess | OPEN |
| R25-PDF | 113 A4 portrait pages, 109 inherited normalized page texts unchanged; 4 new pages visually inspected; no overfull or unresolved references | PASS |

Decisions and limitations: A two-layer Manhattan shell of 48 sites and side-seven packing were chosen to prove a constructive absorption bound, not to optimize the constants. The four geometries keep their prior distinct meanings. The local joint-density condition is stronger than the known Gaussian one-energy marginal bound; no implication from that marginal estimate to the joint-density condition is assumed. A pointwise positive continuous joint density would not establish global J=0. The R25 combined corrector bound is strictly positive at each evaluated order. At the smallest b the floating-point diagonalization of the high-barrier matrix had an eigensolver error relevant to the projection comparison; the numerical test includes the actual cluster eigenvector residual. Analytic inequalities use exact eigenvectors. No Monte Carlo event frequencies, experimental results, or fixed-disorder dc limits were claimed. No external professional solver or GitHub job was used, and no manuscript was uploaded externally. All earlier results are inherited, not re-proved wholesale.

R25-HASH: 119/119 inherited scientific/support files are byte-identical to R24; original R24 ZIP hash and manifest were checked.

## R26 — separated resonant pairs, corrector norm obstruction and infrared tangent measures (2026-12-01 KST)

| ID | Local result | Status |
|---|---|---|
| R26-T1 | Arbitrarily separated even-distance endpoint pair: exact shortest-path Schur coefficient, endpoint tuning, spectral inertia and exterior-independent current projection | CLOSED |
| R26-T2 | Gaussian rare absorption bound with barrier M=(2^-d/b)^(1/(d-1)); optimize d to obtain b exp[-C_s exp(35 sqrt(log(1/b)))] | CLOSED (sufficient asymptotic bound, not a linear slope) |
| R26-T3 | Almost-sure compressed operator-norm obstruction for bounded commutator correctors at any fixed window about zero | CLOSED (does not obstruct trace-L2 convergence) |
| R26-T4 | Quadratic square bound plus unique boundary-regular tangent measure gives exact pointwise dc slope and no sharp atom | CLOSED (implication only; hypothesis not established for fixed weak disorder) |
| R26-D1 | Bounded positive local joint density with oscillatory infrared slope; noncontinuous angular density with convergent slope | CLOSED (abstract measure examples) |
| R26-D2 | Symmetric four-ray joint measure with zero diagonal mass, bounded marginals, weakly continuous optical family and exceptional sharp atom | CLOSED (abstract measure counterexample to a logical implication, not a realization of the Hamiltonian) |
| R26-N1 | Exact Gaussian-integer paths at 4 distances and 4 magnetic origins; exact rational constant checks at 5 distances | 21/21 PASS |
| R26-N2 | Four smooth-ray quadratures, four sharp-ray quadratures, angular tangent quadrature, four oscillatory integrals, one clean Bloch matrix diagnostic | 14/14 PASS (floating point consistency checks, not interval-certified eigenvalues) |
| R26-O1 | Fixed weak-disorder finite positive pointwise dc at mu=0 | OPEN |
| R26-O2 | Fixed weak-disorder global trace-L2 invariant-current extinction | OPEN |
| R26-O3 | Unconditional sharp pointwise Drude extinction and associated slow-ramp excess at mu=0 | OPEN |
| R26-PDF | 117 A4 portrait pages; original 113 normalized page texts identical; four new pages rendered; no page-boundary text, overfull boxes or undefined-reference warnings | PASS |

Decisions and limitations: The proof uses the original magnetic flux and hopping, not an alternate disordered model. Even endpoint distance, a Manhattan neighborhood of thickness 2d, the conservative threshold 4096*32^d and a side-L_d packing are sufficient choices, not optimized device or probability parameters. Extremely small splitting energies cannot reliably be resolved by an ordinary double-precision eigensolver; the new theorem is proved by analytic Neumann series, exact coefficient and rational inequality checks, and Schur inertia, not by numerically diagonalizing those splittings. The rare-event lower bound still tends to zero relative to b. The clean-cube theorem only rules out operator-norm approximation, not trace-L2 extinction. The abstract joint measures identify insufficient premises and are not counterexamples to the original Weyl model. No external professional solver or GitHub Actions run was needed; no manuscript or research data were uploaded externally. The M\"obius and solid torus boundary constructions are retained, not imposed on bulk spectral measures. Earlier proofs are inherited and not exhaustively re-certified.

R26-HASH: R25 ZIP checksum and manifest verified; 123/123 inherited scientific/support files are byte-identical.

## R27 — linear-height separated barriers, direct rectangle and Gaussian-filter certificates, pointwise same-side atom (2026-12-02 KST)

| ID | Local result | Status |
|---|---|---|
| R27-T1 | Marked forward-step Neumann path bound, linear barrier height M >= 65536(d+1), thicker 3d shell, exact Schur-inertia and exterior residual bound | CLOSED |
| R27-T2 | All fixed s>0: rare low-frequency optical mass >= b exp[-C_s(log(1/b)/log log(1/b))^5] for sufficiently small b | CLOSED (sublinear lower bound; not a metallic dc coefficient) |
| R27-T3 | Expected finite-cube joint-current rectangle square-root error e_L and convergent rescaled-rectangle evaluation scheme | CLOSED (error theorem; infinite rescaled measures not proved convergent) |
| R27-T4 | Gaussian heat-filter monotone convergence to global invariant-current norm and explicit finite-block/sampling certificates | CLOSED (limit value unresolved) |
| R27-T5 | Sharp pointwise Drude atom = limit of same-side divided-difference mass; infimum of unconditional upper bounds; finite-rectangle certificates | CLOSED (identity and approximation theorem, not proof atom=0) |
| R27-T6 | Sufficient same-side square-growth criterion for pointwise extinction | CLOSED (premise not established at fixed weak disorder) |
| R27-N1 | Exact rational barrier inequalities at 8 even distances and maximal separation integer tests at 7 b=2^-n | 15/15 PASS |
| R27-N2 | Seeded finite open Weyl matrix tests: rectangle 12, Gaussian filter 12, same-side optical sum rule 12 | 36/36 PASS (ordinary floating point, not certified eigensolver) |
| R27-N3 | Abstract four-ray scalar checks, diagonal mass zero and same-side atom log(2)/4 | 4/4 PASS (abstract measure, not Weyl realization) |
| R27-O1 | Positive finite dc at chemical potential zero, fixed weak disorder | OPEN |
| R27-O2 | Global trace-L2 invariant-current extinction at fixed weak disorder | OPEN |
| R27-O3 | Unconditional sharp m(0)=0 and associated slow-ramp excess at fixed weak disorder | OPEN |
| R27-PDF | 121 A4 portrait pages; 117 inherited page texts identical; 4 new pages rendered; no text outside pages, overfull boxes or unresolved references | PASS |

Decisions and limitations: Preserve the original magnetic two-orbital Gaussian bulk and thermodynamic-first limit order. The new linear barrier bound and 3d shell are constructive sufficient choices, not optimized practical configurations. The asymptotic probability estimate is not a measurement or a simulation of rare events. The new joint rectangle and heat-filter estimates are expectation bounds with explicit finite-volume errors, not uniform samplewise Wegner bounds. The exact limiting atom identity separates same-side energy pairs (including the joint diagonal) from straddling transitions, without presuming continuity of a joint density. Finite upper certificates are not proof of a zero limit; rare absorption lower bounds remain sublinear. No infinite sequence was run. Local integer/Fraction and NumPy/SciPy checks were executed, not external professional solvers; no GitHub Actions job and no external upload. R1--R26 results are inherited, not independently re-proved. Main 98 pages retained; new 4-page supplement appended to the prior 117-page cumulative PDF.

R27-HASH: R26 ZIP checksum and manifest verified; 125/125 inherited scientific/support files are byte-identical.

## R28 — trace-linear infrared comparison and single-cube Gaussian certification (2026-12-09 KST)

| ID | Local result | Status |
|---|---|---|
| R28-T1 | Expected sharp joint-current rectangle comparison, O(log L/L) | CLOSED (using stated inherited R23/R27 interfaces) |
| R28-T2 | Gaussian smoothed projector trace Lipschitz bound and rank-two mismatch integral | CLOSED |
| R28-T3 | Single-cube sharp rectangle concentration and shrinking-resolution protocol | CLOSED (approximation, not tangent-measure convergence) |
| R28-T4 | Single-cube heat and sharp Abel concentration and limiting protocols | CLOSED (certificate limit values unresolved) |
| R28-T5 | Open-box finite-size infrared obstruction and zero atom | CLOSED |
| R28-T6 | Pointwise integrated-filter bound and upper semicontinuity of sharp atom | CLOSED (J=0 or Q_b=o(b) implications only; hypotheses not established at weak disorder) |
| R28-N1 | Finite original Weyl matrix tests: 152; scalar tests: 8 | 160/160 PASS (ordinary floating point; no interval eigensolver) |
| R28-O1 | Positive finite dc at chemical potential zero, fixed weak disorder | OPEN |
| R28-O2 | Global invariant-current extinction at fixed weak disorder | OPEN |
| R28-O3 | Sharp pointwise Drude extinction and associated slow-ramp excess at fixed weak disorder | OPEN |
| R28-PDF | A4 portrait 125 pages, first 121 page texts unchanged, new pages rendered, no page-boundary or unresolved-reference/overfull warnings | PASS |

Decisions and limitations: Same original iid Gaussian bulk, magnetic flux and normalization; use Gaussian smoothing for concentration, magnetic-periodic cube side divisible by four, no additional topological constraint on the bulk. All new results rely on the explicitly stated inherited interfaces, not a comprehensive re-proof of R1--R27. The three new single-cube schedules are sufficient analytical scales, not executed infinite sequences or practical optimum designs. Exact asymptotic values are unresolved; no external professional solver was necessary, no GitHub/Deepnote execution or external upload occurred. No device implementation or experimental validation is claimed. The prior 98-page Main and 23-page supplement are preserved, with R28 adding four pages.

R28-HASH: R27 ZIP checksum and manifest verified; 127/127 inherited scientific/support files byte-identical.

R29: optical shell criterion, regularized optical corrector scaling, integrated constraint proved using inherited R19/R28 interfaces. Three model-specific weak-disorder targets remain OPEN. Abstract scalar checks only.

## R30 — self-avoiding localization and integrated transport lower envelope (2026-12-13 KST)

| ID | Local result | Status |
|---|---|---|
| R30-T1 | Rank-two Gaussian inverse fractional moment improved from 2G_p to 2^p G_p | CLOSED |
| R30-T2 | Eight-step weighted self-avoiding path majorant; rational theta < 0.991 at s >= 66 | CLOSED |
| R30-T3 | Uniform real-energy fractional moment on arbitrary finite open deleted subgraphs | CLOSED |
| R30-T4 | Quadratic infrared optical mass, zero Abel dc, zero atom at every Fermi energy, zero trace-L2 invariant current for s >= 66 | CLOSED in explicit localized sector, using inherited R18 optical interface |
| R30-T5 | Zero specified slow-ramp axial excess for s >= 66 | CLOSED via inherited R21 implication |
| R30-T6 | Q_b >= (16/25)b^2/(b^2+2s^2); energy-integrated Abel lower bound and current spectral window mass >= 17/60 | CLOSED for all s,b > 0; not pointwise dc |
| R30-N1 | All 36 integer path coefficients independently recomputed; rational gamma and transfer inequalities | PASS |
| R30-N2 | Original periodic magnetic 256-orbital finite-matrix trial identities and 15 samplewise variational inequalities | PASS (ordinary floating-point consistency checks) |
| R30-O1 | Fixed weak-disorder finite positive pointwise dc at mu=0 | OPEN |
| R30-O2 | Fixed weak-disorder trace-L2 invariant-current extinction | OPEN |
| R30-O3 | Unconditional sharp m(0)=0 at fixed weak disorder | OPEN |
| R30-PDF | 130 A4 portrait pages, all 126 inherited page texts identical, four new pages rendered | PASS |

Decisions and limitations: p=3/4, eight-step memory, the rational upper transfer constant 90100 and s >= 66 are constructive sufficient choices, not a claimed optimum. The actual weak-disorder transport problem is not solved. The integrated lower bound is compatible with localization and tends to zero at fixed s as b tends to zero. The finite checks do not approximate the certified infinite limits or prove the previous manuscript wholesale. No external professional solver, GitHub Actions, or external upload. The device implementation stage has not been reached. One inherited LaTeX caption package warning (hypcap option ignored for a caption) remains; no overfull or undefined-reference warnings.

R30-HASH: R29 ZIP checksum and all 135 prior manifest entries verified before extraction; 131/131 unchanged inherited files compared byte-for-byte.

## R31 — linear-scale weak-disorder comparison and two-sided current filters (2026-12-14 KST)

| ID | Local result | Status |
|---|---|---|
| R31-T1 | Uniform clean straddling energy separation g=1/200 by exact determinant, root simplicity, trace-square bound and rational inequality | CLOSED (same-Bloch-block transition bound, not a bulk spectral gap) |
| R31-T2 | Deterministic trial Liouville domain and exact centered Gaussian commutator cost | CLOSED |
| R31-T3 | Sharp pointwise bS comparison; clean positive Drude recovery for s=o(b), improving R19 | CLOSED (joint limit, not fixed positive s dc) |
| R31-T4 | Sharp optical window mass converges to clean atom for s=o(r); pointwise atom upper certificate | CLOSED (upper bound only) |
| R31-T5 | Two-sided global filter envelope and upper bound on integrated Drude atom | CLOSED (zero value of fixed weak-disorder atom not established) |
| R31-T6 | Exact rational clean trial bound 377/586 and window mass >=503/1758 | CLOSED |
| R31-N1 | Exact rational inequalities, coefficients and cosine moments | PASS |
| R31-N2 | 4096 original magnetic Bloch blocks, determinant/trace consistency and sampled straddling gap | PASS (ordinary floating point, quadrature not certified) |
| R31-N3 | 24 finite-matrix groups, quadratic split/resolvent bound/samplewise variational checks | 24/24 PASS (not infinite limit evidence) |
| R31-O1 | Fixed weak-disorder finite positive dc at mu=0 | OPEN |
| R31-O2 | Global trace-L2 invariant-current extinction at fixed weak disorder | OPEN |
| R31-O3 | Unconditional sharp m_s(0)=0 at fixed weak disorder and associated slow-ramp excess | OPEN |
| R31-PDF | 134 A4 pages; all 130 prior normalized page texts identical; all four new pages rendered; no page-outside text, overfull or undefined-reference warnings | PASS |

Decisions and limitations: The fixed-disorder question is unchanged; use the original magnetic Weyl model, the thermodynamic-first limit, and original Fermi energy. The clean interband gap is a conservative sufficient constant; the numerical sample minimum is not a rigorous global minimum. The deterministic trial domain argument uses Fourier-polynomial graph-norm approximation and exact Gaussian second moments. The clean and disordered optical response comparison uses the inherited R18/R19/R25/R27 interfaces; R1--R30 are not independently re-proved. The clean filter envelopes bound but do not determine the fixed weak-disorder invariant current or pointwise atom. No specialist external solver, GitHub Actions, Deepnote, external upload or actual device construction; the theory is not at the device implementation stage. One inherited caption/hypcap warning remains. The prior R30 ZIP and manifest were checked, with 134/134 non-edited scientific/support files byte-identical. The appendix is appended to the same paper, not delivered as a separate paper.
