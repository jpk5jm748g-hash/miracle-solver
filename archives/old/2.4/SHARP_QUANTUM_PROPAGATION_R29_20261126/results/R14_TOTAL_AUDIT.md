# R14 total scope and local proof audit
Date: 2026-11-24 KST. Baseline: R14, 95 A4 pages.

## Decision
Overall original research target: NOT CLOSED. The existence of explicit matching upper/lower examples (original target 6) is achieved independently in R05 and R06, and by the clean R01 packet construction. Other targets have exact model-specific results and residual interfaces. This is a scope audit with identified local proof defects, not a formal verification of every sentence of 88 theorem environments.

## Evidence and reproducibility
- Internal archive manifest: all 226 recorded SHA-256 entries matched before any reruns; archive has 227 files including the manifest.
- Archive SHA-256 matched the external manifest. Standalone .tex and STATUS also matched.
- Standalone PDF byte hash does not match the external manifest; the archived paper.pdf matches. Both have 95 pages, identical page-by-page extracted text and identical rendered pixel arrays at scale 0.7. No content corruption established; use archived PDF as canonical, or regenerate the external checksum for the actual distribution copy.
- Previous R14 package contains 15 predecessor rerun logs. This audit reran verify_r14_quality_aware.py: PASS 10033; optimum (4,0),(18,1), 88.1406388187677 ebit/s. No claim that all predecessor programs were rerun today.
- Independently checked R02 finite resolvent with exact rational paired sums and a direct 36-by-36 numerical Liouvillian resolvent: correct 1/4; unshifted symmetric finite sum 1/3; direct 0.24999999999999992.

## Exact local repairs before R15
1. R01, thm:twist, monolithic line 351: the opposite winding at first full wrap has distance -L on a 2L cycle, not distance outside the front. At t=L/(2J), |J_L(L)|=|J_{-L}(L)|=O(L^{-1/3}) with nonzero leading coefficient, so exponential suppression of all competing image terms is unjustified. Retain the exact winding identity and derive packet saturation directly in the discrete Fourier basis, controlling the periodized packet truncation and cubic dispersion error. No need to suppress the opposite image term individually.
2. R01, thm:loss, line 433: coherent and dephasing generators do not mutually commute. Only the uniform loss generator needs to commute with each. On the one-excitation block K=-i[h,.], D=gamma(Pi-I); for R=|x><x|, D R=0, D K R=-gamma K R, so [K,D]R=gamma K R. Replace the mutual-commutation claim by [L_loss,K]=[L_loss,D]=0 on the vacuum/one-excitation block; the stated capacity converse survives.
3. R02, thm:r02resolvent, lines 523--535: finite Fourier averaging must use the actual reciprocal grid with E(k+q)-E(k), or the shifted grid k+q/2 in the symmetric expression. The later prop:r02twistedres (752--765) already uses the correct formula. N=6,J=gamma=s=1,q=pi gives A=1/5, Phi_hat=1/4; naive symmetric sum on unshifted grid A=1/4, Phi_hat=1/3. The infinite integral and existing correct finite code are not invalidated.
4. Numerical evidence: finite-packet bound is an analytic inequality evaluated using a double-precision FFT truncation norm (verify_propagation.py). Treat quoted numeric lower-bound digits as floating-point evaluated, unless a rigorous outward error interval is added. Do not substitute machine tests for theorem proof.

## Residual target ledger
1. Sharp full-algebra noncommuting open lattice locality: explicitly specify local superoperators, support, cb/operator norms, range, resource and time units; derive computable LR constants and exact threshold/optimality for specified interacting open model. Existing R01 bound is Hamiltonian; R02 is one-excitation; R04 is commuting; R05 discrete circuit.
2. Operational lower bound with active interactions in multi-excitation sectors and simultaneous noncommuting noise: define T_epsilon for a sender/receiver code and fixed admissible operations and derive matching upper/lower estimates; distinguish correlation, scrambling, signalling, and reference-preserving transmission. Include nonseparable twists; cannot reuse single-particle sector proof when interactions act nontrivially there.
3. Long-range: current alpha>3 is summability and algebraic-tail sufficient condition in 3D, not sharp propagation law. Incorporate established alpha>7 linear-cone and 6<alpha<7 scaling results under their respective Hamiltonian hypotheses, including endpoint/logarithmic qualifications; do not claim general Lindblad or exact constants without proof.
4. Open finite-to-infinite: explicit local observable norm error and channel diamond error bounds uniform in volume, including a growing distance/time sequence and wrapping when appropriate. Fixed-time limits and finite clean winding sums do not certify all growing-time limits.
5. General quantum channel: R08 gives exact Q>0 threshold, not exact positive value. Need regularized coherent-information bounds matching for defined p,c subfamily; include cross-channel correlated memory, simultaneous multipath coding and general multi-excitation encodings. Do not assume additivity.
6. Microscopic network interface: R10 ideal erasure edges, R11--R14 Bernoulli flagged phase-Bell links; map lattice Hamiltonian and physical Lindblad model to actual link instrument probabilities/visibility/costs, then extend to finite many-link scheduling with memory, gates, latency, finite distillation; specify finite MDP state/action constraints, Bellman upper certificate and attainable lower policy. R14 2-link restricted policy need not be revisited.
7. Device/experimental validation: separately required only for actual hardware claims. Measured coupling, loss, success instrument calibration, memory and gate data are absent; synthetic rates are not measured device performance.

## Source inventory
All theorem/lemma/proposition/corollary environments in the 304 KB monolithic source are indexed below by source line and revision, so no revision is omitted from the scope ledger. Index is not a claim of independent formal verification of all theorems.

- R01 | line 141 | theorem | Explicit interacting-system Lieb--Robinson bound
- R01 | line 188 | theorem | Sharp exponential envelope and front
- R01 | line 210 | corollary | Operator-front lower bound
- R01 | line 241 | lemma | Finite support and dispersion certificates
- R01 | line 258 | theorem | Sharp attainable one-dimensional qubit speed
- R01 | line 303 | theorem | Exact three-dimensional reachable velocity box
- R01 | line 336 | theorem | Exact twisted winding formula and parity distance
- R01 | line 378 | theorem | Exact one-excitation Gaussian master equation
- R01 | line 400 | theorem | Exact loss channel and capacity converse
- R01 | line 468 | proposition | Volume-uniform polynomial-tail regime
- R02 | line 523 | theorem | Exact Gaussian renewal resolvent
- R02 | line 571 | theorem | Exact all-dimensional moment tensor and Gaussian limit
- R02 | line 637 | corollary | Closed one-dimensional resolvent and anisotropic $T^3$ tensor
- R02 | line 687 | theorem | Noise-independent Chernoff exterior
- R02 | line 752 | proposition | Exact noisy twisted-cycle resolvent
- R02 | line 790 | theorem | Exact full-output phase distinguishability
- R03 | line 914 | theorem | An all-time dark antipodal transition
- R03 | line 937 | corollary | Local phase protection with nonuniform paired rates
- R03 | line 945 | theorem | Exact classical--quantum capacity separation
- R03 | line 1008 | theorem | Exact first nonzero population Taylor coefficient
- R03 | line 1062 | proposition | Explicit loss, no-jump, Zeno, and exterior bounds
- R03 | line 1084 | proposition | Long-time finite-cycle limit
- R03 | line 1093 | proposition | Explicit flux-error bound and shortest-path sensitivity
- R03 | line 1117 | corollary | Antipodal dark cross-sections in separable $T^3$ and solid tori
- R04 | line 1207 | theorem | Exact full many-body commutator and strict one-hop support
- R04 | line 1247 | corollary | Parent-model density coupling with zero hopping
- R04 | line 1274 | theorem | Exact noisy full-algebra bound, attained
- R04 | line 1308 | theorem | Exact Gaussian characteristic-function envelope
- R04 | line 1350 | theorem | Attainable, global one-use binary signalling optimum
- R04 | line 1405 | theorem | Exact product-input entanglement bound and perfect controlled transfer
- R04 | line 1464 | theorem | Correlation without a communication channel
- R04 | line 1543 | theorem | Volume-uniform exact algebraic tail and norm limit
- R05 | line 1696 | lemma | Exact microscopic exchange pulse
- R05 | line 1718 | theorem | Exact local-circuit light cone and sharp depth
- R05 | line 1765 | corollary | A noncommuting Floquet circuit attaining one edge per layer
- R05 | line 1785 | theorem | Exact thermodynamic-limit automorphism for driven local circuits
- R05 | line 1833 | theorem | Computable shortest-depth metrics
- R05 | line 1886 | theorem | Exact amplitude damping and one-pass optimal latency
- R05 | line 1946 | theorem | Exact non-Markovian Gaussian coupling-error channel
- R05 | line 2049 | theorem | Exact noisy-path quantum capacity and optimal reliability route
- R05 | line 2096 | corollary | Uniform noisy-hop distance threshold
- R06 | line 2198 | lemma | Mirror symmetry and alternating spectral parity
- R06 | line 2210 | theorem | Sharp static XY endpoint perfect-transfer speed limit
- R06 | line 2257 | corollary | Genuinely interacting microscopic extension with an exact code-sector optimum
- R06 | line 2274 | theorem | Globally optimal measurement time and exact positive-capacity threshold
- R06 | line 2310 | theorem | Two-sided finite-time path certificate including exact holonomy cancellation
- R06 | line 2331 | theorem | Volume-uniform static nearest-neighbour perturbation guarantee
- R07 | line 2387 | lemma | Exact non-Hermitian-jump representation
- R07 | line 2417 | proposition | Sharp coherent geodesic branch
- R07 | line 2434 | theorem | Graph-universal first activation coefficient
- R07 | line 2466 | corollary | A computable all-time finite-volume error envelope
- R07 | line 2481 | theorem | Necessary and sufficient entanglement-breaking condition
- R07 | line 2507 | corollary | A finite Krylov test for permanent receiver darkness
- R07 | line 2536 | theorem | Exactly optimal dephasing placement at fixed rate budget
- R07 | line 2554 | theorem | First exact coherence leakage from broken rate symmetry
- R08 | line 2621 | theorem | Exact necessary and sufficient positive-capacity criterion
- R08 | line 2671 | corollary | Three exactly distinct local-channel regimes
- R08 | line 2690 | corollary | Local capacity of a dephased, potentially twisted spin graph
- R08 | line 2703 | theorem | Constructive preservation of positive capacity under imperfect transfer
- R09 | line 2783 | theorem | Closure of the serial receiver-channel family
- R09 | line 2799 | corollary | Sharp hop ceiling under uniform per-edge envelopes
- R09 | line 2816 | theorem | Exact characteristic-function criterion; jointly Gaussian specialization
- R09 | line 2840 | theorem | Exact extrema over all admissible Gaussian correlations
- R09 | line 2860 | corollary | Exact cancellation and reversal under Gaussian correlations
- R09 | line 2882 | theorem | Pareto-complete exact end-to-end capacity routing
- R09 | line 2900 | theorem | Exact one-variable formula for entanglement-assisted classical capacity
- R10 | line 2953 | theorem | Exact parallel-use repeater-assisted cut/flow law
- R10 | line 2968 | theorem | Exact integer output and nonasymptotic ledger
- R10 | line 2995 | corollary | Two-link and multipath separation
- R11 | line 3072 | theorem | Exact renewal distribution and waiting-time moments
- R11 | line 3091 | theorem | Exact Bell-state output under memory Lindbladians
- R11 | line 3112 | lemma | Sharp distillable entanglement of the phase-Bell family
- R11 | line 3119 | theorem | Exact throughput for the prescribed renewal-swap protocol
- R11 | line 3130 | corollary | Closed moment expression and rigorous finite-sum bounds
- R11 | line 3152 | corollary | Causal timing separation and exact limiting benchmarks
- R12 | line 3227 | theorem | Closed finite-deadline episode distribution and time ledger
- R12 | line 3239 | theorem | Exact flagged distillable throughput under causal early reset
- R12 | line 3253 | theorem | Monotone marginal rate and sharp optimal-deadline certificate
- R12 | line 3281 | corollary | Exactly optimal no-dephasing policy
- R12 | line 3297 | theorem | Exact total-slot probability generating function and tails
- R13 | line 3358 | theorem | Exact asymmetric episode ledger and throughput
- R13 | line 3387 | theorem | Finite necessary-and-sufficient global switching certificate
- R13 | line 3403 | corollary | One-dimensional fractional-programming construction
- R13 | line 3411 | theorem | Asymmetric completion-time transform
- R14 | line 3494 | theorem | Sharp herald-quality-aware throughput theorem
- R14 | line 3514 | theorem | Globally optimal state-dependent stopping and finite certificate
- R14 | line 3530 | corollary | One-dimensional root and quality ordering
- R14 | line 3538 | proposition | Label-resolved first-acceptance generating function
