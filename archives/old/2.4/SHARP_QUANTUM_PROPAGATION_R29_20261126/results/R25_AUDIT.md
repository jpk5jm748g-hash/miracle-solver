# R25 source and proof-boundary audit
Date: 2026-11-25 KST.

R20 archive manifest: 263/263. All 15 predecessor r*.tex modules are byte-identical. R20 separately distributed PDFs fail the old outer hashes; all three have identical page counts and extracted text to archived copies. Use the archive as authority.

Inventory of 115 theorem/lemma/proposition/corollary declarations (mechanical index; not independent formal validation of every historical proof):

| Source | Line | Declaration |
|---|---:|---|
| `main.tex` | 142 | `\begin{theorem}[Explicit interacting-system Lieb--Robinson bound]\label{thm:LR}` |
| `main.tex` | 189 | `\begin{theorem}[Sharp exponential envelope and front]\label{thm:bessel}` |
| `main.tex` | 211 | `\begin{corollary}[Operator-front lower bound]\label{cor:comm}` |
| `main.tex` | 242 | `\begin{lemma}[Finite support and dispersion certificates]\label{lem:packetcert}` |
| `main.tex` | 259 | `\begin{theorem}[Sharp attainable one-dimensional qubit speed]\label{thm:packet}` |
| `main.tex` | 304 | `\begin{theorem}[Exact three-dimensional reachable velocity box]\label{thm:3d}` |
| `main.tex` | 337 | `\begin{theorem}[Exact twisted winding formula and parity distance]\label{thm:twist}` |
| `main.tex` | 387 | `\begin{theorem}[Exact one-excitation Gaussian master equation]\label{thm:gaussian}` |
| `main.tex` | 409 | `\begin{theorem}[Exact loss channel and capacity converse]\label{thm:loss}` |
| `main.tex` | 477 | `\begin{proposition}[Volume-uniform polynomial-tail regime]\label{prop:long}` |
| `r02_gaussian_extension.tex` | 30 | `\begin{theorem}[Exact Gaussian renewal resolvent]\label{thm:r02resolvent}` |
| `r02_gaussian_extension.tex` | 81 | `\begin{theorem}[Exact all-dimensional moment tensor and Gaussian limit]\label{thm:r02diffusion}` |
| `r02_gaussian_extension.tex` | 147 | `\begin{corollary}[Closed one-dimensional resolvent and anisotropic $T^3$ tensor]\label{cor:r02explicit}` |
| `r02_gaussian_extension.tex` | 197 | `\begin{theorem}[Noise-independent Chernoff exterior]\label{thm:r02tail}` |
| `r02_gaussian_extension.tex` | 262 | `\begin{proposition}[Exact noisy twisted-cycle resolvent]\label{prop:r02twistedres}` |
| `r02_gaussian_extension.tex` | 300 | `\begin{theorem}[Exact full-output phase distinguishability]\label{thm:r02phase}` |
| `r03_dark_channel.tex` | 21 | `\begin{theorem}[An all-time dark antipodal transition]\label{thm:r03dark}` |
| `r03_dark_channel.tex` | 44 | `\begin{corollary}[Local phase protection with nonuniform paired rates]\label{cor:r03rates}` |
| `r03_dark_channel.tex` | 52 | `\begin{theorem}[Exact classical--quantum capacity separation]\label{thm:r03channel}` |
| `r03_dark_channel.tex` | 115 | `\begin{theorem}[Exact first nonzero population Taylor coefficient]\label{thm:r03short}` |
| `r03_dark_channel.tex` | 169 | `\begin{proposition}[Explicit loss, no-jump, Zeno, and exterior bounds]\label{prop:r03upper}` |
| `r03_dark_channel.tex` | 191 | `\begin{proposition}[Long-time finite-cycle limit]\label{prop:r03equilibrium}` |
| `r03_dark_channel.tex` | 200 | `\begin{proposition}[Explicit flux-error bound and shortest-path sensitivity]\label{prop:r03flux}` |
| `r03_dark_channel.tex` | 224 | `\begin{corollary}[Antipodal dark cross-sections in separable $T^3$ and solid tori]\label{cor:r03torus}` |
| `r04_commuting_manybody.tex` | 37 | `\begin{theorem}[Exact full many-body commutator and strict one-hop support]\label{thm:r04exact}` |
| `r04_commuting_manybody.tex` | 77 | `\begin{corollary}[Parent-model density coupling with zero hopping]\label{cor:r04parent}` |
| `r04_commuting_manybody.tex` | 104 | `\begin{theorem}[Exact noisy full-algebra bound, attained]\label{thm:r04noise}` |
| `r04_commuting_manybody.tex` | 138 | `\begin{theorem}[Exact Gaussian characteristic-function envelope]\label{thm:r04colored}` |
| `r04_commuting_manybody.tex` | 180 | `\begin{theorem}[Attainable, global one-use binary signalling optimum]\label{thm:r04signalling}` |
| `r04_commuting_manybody.tex` | 235 | `\begin{theorem}[Exact product-input entanglement bound and perfect controlled transfer]\label{thm:r04swap}` |
| `r04_commuting_manybody.tex` | 294 | `\begin{theorem}[Correlation without a communication channel]\label{thm:r04corr}` |
| `r04_commuting_manybody.tex` | 373 | `\begin{theorem}[Volume-uniform exact algebraic tail and norm limit]\label{thm:r04long}` |
| `r05_noncommuting_routes.tex` | 34 | `\begin{lemma}[Exact microscopic exchange pulse]\label{lem:r05pulse}` |
| `r05_noncommuting_routes.tex` | 56 | `\begin{theorem}[Exact local-circuit light cone and sharp depth]\label{thm:r05depth}` |
| `r05_noncommuting_routes.tex` | 103 | `\begin{corollary}[A noncommuting Floquet circuit attaining one edge per layer]` |
| `r05_noncommuting_routes.tex` | 123 | `\begin{theorem}[Exact thermodynamic-limit automorphism for driven local circuits]` |
| `r05_noncommuting_routes.tex` | 171 | `\begin{theorem}[Computable shortest-depth metrics]\label{thm:r05geometry}` |
| `r05_noncommuting_routes.tex` | 224 | `\begin{theorem}[Exact amplitude damping and one-pass optimal latency]` |
| `r05_noncommuting_routes.tex` | 284 | `\begin{theorem}[Exact non-Markovian Gaussian coupling-error channel]` |
| `r05_noncommuting_routes.tex` | 387 | `\begin{theorem}[Exact noisy-path quantum capacity and optimal reliability route]` |
| `r05_noncommuting_routes.tex` | 434 | `\begin{corollary}[Uniform noisy-hop distance threshold]\label{cor:r05uniform}` |
| `r06_static_optimal.tex` | 12 | `\begin{lemma}[Mirror symmetry and alternating spectral parity]\label{lem:r06mirror}` |
| `r06_static_optimal.tex` | 24 | `\begin{theorem}[Sharp static XY endpoint perfect-transfer speed limit]\label{thm:r06PST}` |
| `r06_static_optimal.tex` | 71 | `\begin{corollary}[Genuinely interacting microscopic extension with an exact code-sector optimum]\label{cor:r06U}` |
| `r06_static_optimal.tex` | 88 | `\begin{theorem}[Globally optimal measurement time and exact positive-capacity threshold]\label{thm:r06loss}` |
| `r06_static_optimal.tex` | 124 | `\begin{theorem}[Two-sided finite-time path certificate including exact holonomy cancellation]\label{thm:r06paths}` |
| `r06_static_optimal.tex` | 145 | `\begin{theorem}[Volume-uniform static nearest-neighbour perturbation guarantee]\label{thm:r06robust}` |
| `r07_general_graph_darkport.tex` | 28 | `\begin{lemma}[Exact non-Hermitian-jump representation]\label{lem:r07jump}` |
| `r07_general_graph_darkport.tex` | 58 | `\begin{proposition}[Sharp coherent geodesic branch]\label{prop:r07bright}` |
| `r07_general_graph_darkport.tex` | 75 | `\begin{theorem}[Graph-universal first activation coefficient]\label{thm:r07general}` |
| `r07_general_graph_darkport.tex` | 107 | `\begin{corollary}[A computable all-time finite-volume error envelope]\label{cor:r07remainder}` |
| `r07_general_graph_darkport.tex` | 122 | `\begin{theorem}[Necessary and sufficient entanglement-breaking condition]\label{thm:r07eb}` |
| `r07_general_graph_darkport.tex` | 148 | `\begin{corollary}[A finite Krylov test for permanent receiver darkness]\label{cor:r07krylov}` |
| `r07_general_graph_darkport.tex` | 177 | `\begin{theorem}[Exactly optimal dephasing placement at fixed rate budget]\label{thm:r07placement}` |
| `r07_general_graph_darkport.tex` | 195 | `\begin{theorem}[First exact coherence leakage from broken rate symmetry]\label{thm:r07leak}` |
| `r08_exact_quantum_capacity.tex` | 24 | `\begin{theorem}[Exact necessary and sufficient positive-capacity criterion]\label{thm:r08capacity}` |
| `r08_exact_quantum_capacity.tex` | 74 | `\begin{corollary}[Three exactly distinct local-channel regimes]\label{cor:r08trichotomy}` |
| `r08_exact_quantum_capacity.tex` | 93 | `\begin{corollary}[Local capacity of a dephased, potentially twisted spin graph]\label{cor:r08graph}` |
| `r08_exact_quantum_capacity.tex` | 106 | `\begin{theorem}[Constructive preservation of positive capacity under imperfect transfer]\label{thm:r08robust}` |
| `r09_multihop_covariance.tex` | 7 | `\begin{theorem}[Closure of the serial receiver-channel family]\label{thm:r09cascade}` |
| `r09_multihop_covariance.tex` | 23 | `\begin{corollary}[Sharp hop ceiling under uniform per-edge envelopes]\label{cor:r09hop}` |
| `r09_multihop_covariance.tex` | 40 | `\begin{theorem}[Exact characteristic-function criterion; jointly Gaussian specialization]\label{thm:r09gaussian}` |
| `r09_multihop_covariance.tex` | 64 | `\begin{theorem}[Exact extrema over all admissible Gaussian correlations]\label{thm:r09covariance}` |
| `r09_multihop_covariance.tex` | 84 | `\begin{corollary}[Exact cancellation and reversal under Gaussian correlations]\label{cor:r09cancel}` |
| `r09_multihop_covariance.tex` | 106 | `\begin{theorem}[Pareto-complete exact end-to-end capacity routing]\label{thm:r09pareto}` |
| `r09_multihop_covariance.tex` | 124 | `\begin{theorem}[Exact one-variable formula for entanglement-assisted classical capacity]\label{thm:r09EA}` |
| `r10_repeater_mincut.tex` | 16 | `\begin{theorem}[Exact parallel-use repeater-assisted cut/flow law]\label{thm:r10cut}` |
| `r10_repeater_mincut.tex` | 31 | `\begin{theorem}[Exact integer output and nonasymptotic ledger]\label{thm:r10finite}` |
| `r10_repeater_mincut.tex` | 58 | `\begin{corollary}[Two-link and multipath separation]\label{cor:r10sep}` |
| `r11_memory_latency.tex` | 16 | `\begin{theorem}[Exact renewal distribution and waiting-time moments]\label{thm:r11waiting}` |
| `r11_memory_latency.tex` | 35 | `\begin{theorem}[Exact Bell-state output under memory Lindbladians]\label{thm:r11bell}` |
| `r11_memory_latency.tex` | 56 | `\begin{lemma}[Sharp distillable entanglement of the phase-Bell family]\label{lem:r11distill}` |
| `r11_memory_latency.tex` | 63 | `\begin{theorem}[Exact throughput for the prescribed renewal-swap protocol]\label{thm:r11rate}` |
| `r11_memory_latency.tex` | 74 | `\begin{corollary}[Closed moment expression and rigorous finite-sum bounds]\label{cor:r11bounds}` |
| `r11_memory_latency.tex` | 96 | `\begin{corollary}[Causal timing separation and exact limiting benchmarks]\label{cor:r11limit}` |
| `r12_early_restart.tex` | 15 | `\begin{theorem}[Closed finite-deadline episode distribution and time ledger]\label{thm:r12episode}` |
| `r12_early_restart.tex` | 27 | `\begin{theorem}[Exact flagged distillable throughput under causal early reset]\label{thm:r12rate}` |
| `r12_early_restart.tex` | 41 | `\begin{theorem}[Monotone marginal rate and sharp optimal-deadline certificate]\label{thm:r12opt}` |
| `r12_early_restart.tex` | 69 | `\begin{corollary}[Exactly optimal no-dephasing policy]\label{cor:r12noiseless}` |
| `r12_early_restart.tex` | 85 | `\begin{theorem}[Exact total-slot probability generating function and tails]\label{thm:r12pgf}` |
| `r13_asymmetric_optimal.tex` | 17 | `\begin{theorem}[Exact asymmetric episode ledger and throughput]\label{thm:r13ledger}` |
| `r13_asymmetric_optimal.tex` | 46 | `\begin{theorem}[Finite necessary-and-sufficient global switching certificate]\label{thm:r13global}` |
| `r13_asymmetric_optimal.tex` | 62 | `\begin{corollary}[One-dimensional fractional-programming construction]\label{cor:r13root}` |
| `r13_asymmetric_optimal.tex` | 70 | `\begin{theorem}[Asymmetric completion-time transform]\label{thm:r13pgf}` |
| `r14_quality_aware_optimal.tex` | 43 | `\begin{theorem}[Sharp herald-quality-aware throughput theorem]\label{thm:r14rate}` |
| `r14_quality_aware_optimal.tex` | 63 | `\begin{theorem}[Globally optimal state-dependent stopping and finite certificate]\label{thm:r14global}` |
| `r14_quality_aware_optimal.tex` | 79 | `\begin{corollary}[One-dimensional root and quality ordering]\label{cor:r14root}` |
| `r14_quality_aware_optimal.tex` | 87 | `\begin{proposition}[Label-resolved first-acceptance generating function]\label{prop:r14pgf}` |
| `r15_r20_supplement.tex` | 18 | `Theorem R15.1 (Path-matrix bound).` |
| `r15_r20_supplement.tex` | 40 | `Corollary R15.2 (Classical Gaussian fields).` |
| `r15_r20_supplement.tex` | 42 | `Corollary R15.3 (Operational separation).` |
| `r15_r20_supplement.tex` | 50 | `Theorem R16.1 (A noncommuting dissipative exclusion chain).` |
| `r15_r20_supplement.tex` | 76 | `Theorem R16.2 (Autonomous multi-excitation mirror with active interactions).` |
| `r15_r20_supplement.tex` | 88 | `Corollary R16.3 (Simultaneous noncommuting noise).` |
| `r15_r20_supplement.tex` | 91 | `Theorem R17.1 (Explicit open long-range bound).` |
| `r15_r20_supplement.tex` | 109 | `Theorem R17.2 (Sharp directional ballistic speed for summable hopping).` |
| `r15_r20_supplement.tex` | 126 | `Theorem R18.1 (Finite-volume truncation with a reference).` |
| `r15_r20_supplement.tex` | 143 | `Corollary R18.2 (Infinite dynamics and joint scaling).` |
| `r15_r20_supplement.tex` | 157 | `Corollary R18.3 (Correlations versus influence).` |
| `r15_r20_supplement.tex` | 160 | `Theorem R19.1 (Generalized dephasing with arbitrary Gaussian correlations within a block).` |
| `r15_r20_supplement.tex` | 172 | `Corollary R19.2 (Collective phase protection).` |
| `r15_r20_supplement.tex` | 178 | `Proposition R19.3 (Mixed damping/dephasing ledger).` |
| `r15_r20_supplement.tex` | 195 | `Theorem R20.1 (Microscopic heralded link).` |
| `r15_r20_supplement.tex` | 206 | `Theorem R20.2 (Finite many-link scheduling certificate).` |
| `r21_r25.tex` | 7 | `Theorem R21.1 (All causal policies, arbitrary finite number of links).` |
| `r21_r25.tex` | 35 | `Theorem R22.1 (Sharp signalling envelope).` |
| `r21_r25.tex` | 45 | `Corollary R22.2 (Exact leading coefficient).` |
| `r21_r25.tex` | 52 | `Theorem R23.1 (Exact worst-case truncation probability).` |
| `r21_r25.tex` | 62 | `Corollary R23.2 (Sharp fixed-time power-law exponent).` |
| `r21_r25.tex` | 71 | `Theorem R24.1 (Degradability classification in the positive interior).` |
| `r21_r25.tex` | 83 | `Proposition R24.2 (Explicit block-code lower bounds).` |
| `r21_r25.tex` | 95 | `Proposition R24.3 (Vanishing converse near the exact zero boundary).` |
| `r21_r25.tex` | 105 | `Corollary R24.4 (What unit efficiency means).` |
| `r21_r25.tex` | 108 | `Theorem R25.1 (Correlated phase errors inside independent blocks).` |
| `r21_r25.tex` | 116 | `Corollary R25.2 (All adaptive LOCC on a finite distillable network).` |

## Residual interfaces after R25
- R15/R16: general GKSL optimal velocity and fixed-noise matching operational lower bounds remain open; R22 closes the prescribed bounded-rate random-channel class, with classical saturation on general graphs and quantum saturation on a chain.
- R17: fixed-time spatial exponent is optimal for the entire specified power-law envelope class. The joint t,r asymptotic general open-system cone is not proved sharp.
- R18: exact worst-case truncation probability for the prescribed-clock class; general GKSL sufficient buffer bounds retained, necessity outside the subclass unproved.
- R19: correlated Gaussian dephasing block capacity is exact; R24 proves the generic mixed interior is not degradable and adds block lower/continuity upper bounds. Exact positive capacity and cross-block arbitrary memory remain unproved.
- R20: R21 solves arbitrary finite pure-survival simultaneous-completion scheduling; R25 solves ideal-memory flagged Pauli phase-error networks with arbitrary adaptive LOCC. General finite-memory early-swapping, correlated loss and unheralded error control remain unresolved.
- No hardware measurements or calibration were supplied. Neither rate-optimality nor unit logical fidelity entails 100% physical efficiency.

## Verification scope
R21–R25: 1,072 checks PASS. R15–R20: 550 checks rerun PASS in this turn. R01–R14: previous R20 run logs retained; not individually rerun in this turn.
