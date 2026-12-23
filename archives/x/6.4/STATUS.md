# Cumulative V12 verification ledger — 2026-12-14 KST

## New analytical results
- Theorem 61.1: finite normal-form construction separates a finite-temporal-jet reference and a smoothing memory remainder, with uniform Lipschitz bounds in finitely many high background seminorms on bounded families. For common terminal background histories the local subtraction cancels and the conserved renormalized current difference is controlled. For different jets, the local reference finite part, derivative-loss-free forward PDE and uniform bare spatial-regulator matching remain open. Not a general coupled continuum proof.
- Theorem 62.1: linkwise factorial electric-flux truncation bound, with exact rational geometric-series majorant for the V11 cube. Bound at R=12 below 1.2170e-9 for the exact graph evolution, no R=12 calculation performed.
- Theorem 62.2: exact-arithmetic midpoint and state-dependent integrated leakage error inequalities; separate internal time error and flux error. The R=3, 120-step total evaluated bound .0048912232 assumes exact midpoint exponentials and uses numerical state norms. The floating point evaluation is NOT a rigorous interval enclosure of actual computer error. The independent rational a priori bound requires no computed state.
- Theorem 63.1: cyclic fixed-ledger storage optimality and sharp minimum spill-free capacity by maximum circular increment sum for negative period net increment. Repeated operations require verified reset and no double-crediting initial stock. This is not optimality over pulses or physical hardware.

## Actual calculations and reproducibility
- V11 authoritative ZIP extracted, all 83 SHA-256 entries checked. Prior manifest, source, results, plots, historical status and logs retained. Existing manuscript extended, not independently fully recertified.
- `quantum_cube_v12.py`: vectorized integer-coded Gauss basis, same V11 single open 3D cube and initial checkerboard product state. R=2 (120 steps) and R=3 (60 and 120 steps) completed. R=3 256285 states, 3990108 interaction nonzeros, exact integer Gauss residual zero, Hermiticity check passed. R=3 120-step excitation .25678043580054, reduced matter purity .584586660057953, leakage trapezoid .000216588163163; maximum R=3 norm residual 4.086e-14. R=2 reproduces V11 values. The R=3 run removed the prior compute bottleneck. No R>=4 evolution or interacting spatial continuum simulation. The excitation is not a scattering pair count; the specified embedding defines purity.
- `cube_error_v12.py`: new 120-step R=3 rerun evaluates Schur leakage norm, midpoint and integrated leakage formula. Exact fractions for R=1..12 a priori bound retained. R=3 final midpoint norm bound .0016781203919; estimated upper bound for exact midpoint trajectory vs full graph .0048912231765; no interval rounding or numerical exponential certificate. All state-dependent quantities labeled evaluated rather than outward rounded.
- `memory_current_v12.py`: 12 prescribed-field runs K=2,3,4 at 120 steps and K=4,5,6 at 240 steps, two amplitudes .20,.21. 3D continuum Fourier cutoff, varying x component of spatial profile along z polarization, transverse block decomposition. Endpoint free covariance current and count; max charge continuity residual 3.176e-19 and orthogonality residual 2.028e-13. At K=6, b=.20 mean pairs .117526369245 and max current .005051668670. Current convergence is nonmonotonic at tested cutoffs and not numerically certified. Refinement initially executed as separate command (recorded log) then incorporated into default reproduction. No coupled renormalized lattice-to-continuum simulation.
- `cyclic_buffer_v12.py`: 3120 exact small integer tests of clip identity, cyclic optimum vs dynamic programming, and capacity identity. Same V10 reference pulse, V11 loss scenario; 8000/16000 samples. Refined C*=2.099962357395289 wall-equivalent dimensionless, initial stock .3769372051223427, cyclic efficiency .555783736170601, empty-start at capacity 3 .5178176497257265. Hypothetical coefficients source .9, matched collection .95, eligible return .95, auxiliary .02 U. No measured physical source, reset, radiation, transport or storage performance. Functional cyclic control blueprint includes periodic-state/reset verification gate.
- Local Python 3.13.5, NumPy/SciPy and exact integer/rational arithmetic only. No professional external solver, GitHub Actions, Deepnote, physical experiment or formal proof-assistant certification. No fabricated hardware parameters or fabrication approval.
- English cumulative manuscript 93 A4 pages, successful three-pass LaTeX build, no unresolved cross references/overfull warnings in final build log. Rendered and inspected first four and last eleven pages; historical middle pages not independently rerendered at full size this turn. Blueprint visually inspected.

**Global status NOT CLOSED.** The nonlinear spatial forward renormalized vacuum response for arbitrary fields, microscopic interacting nonzero-charge QED4 including UV/IR limits, and physically qualified apparatus optimum are still unresolved. No full research 100% or physical wall-plug 100% claim.

---
## Historical V11 and prior ledgers (unchanged)
# Cumulative V11 verification ledger — 2026-12-13 KST

## New analytical results and domain
- V11 covariant heat evaluation theorem: gauge-covariant heat evaluation of a smooth Hadamard-subtracted kernel, explicit O(epsilon) error in each fixed-background C^k seminorm, exact spatially smoothed continuity and solid-torus flux. This is an evaluation of the already-renormalized current using established external-field theory, NOT a bare-lattice continuum limit or a forward nonlinear PDE existence proof. No numerical Hadamard kernel evaluation performed.
- V11 Hausdorff criterion: necessary and sufficient positive compactified moment sequence test, unique two-point measure reconstruction, explicit Lipschitz response error and endpoint defect identification. Does not construct microscopic QED or higher correlations.
- V11 driven quantum compression: exact state-dependent flux-leakage residual bound, time-dependent work identity, midpoint internal-residual estimate. Valid on fixed finite graph; no uniform spatial-UV control.
- V11 finite-buffer routing: greedy globally optimal for fixed chronological demands/returns under the stated lossless storage-state model, capacity and rate limits, initially empty, no terminal export credit. Not the optimum over pulses or real hardware.

## Actual new calculations
- Original authoritative V10 ZIP extracted; all 68 SHA-256 entries verified. Original manifest preserved. Existing code, numerical data, figures and design documents retained. Prior proofs and all previous integrations not independently recertified.
- `quantum_cube_v11.py`: single open 3D cube, eight sites, twelve links, six magnetic faces, spinless staggered fermion per site, half-filled zero-flux checkerboard product initial state (not interacting vacuum), driven x-link flux offset. Dimensionless ce=.5,m=.7,h=.16,gM=.08,T=2,amplitude=.8. Three completed runs: R=1 with 120/240 steps and R=2 with 120 steps; 3197 and 46185 Gauss-physical basis states. Hermiticity and Gauss checked exactly by integer basis and matrix symmetry, maximum norm residual 1.43e-14. R=2 matter excitation .2567772194, embedding-specific reduced matter purity .5845907961, leakage integral trapezoid estimate .0098093604. Excitation not a free-out pair count; purity is for the specified occupation/flux embedding, not a unique local gauge-invariant entanglement measure. Work quadrature discrepancy R=1 6.55e-6 -> 1.64e-6 with step doubling; R=2 6.61e-6. Leakage estimates not interval-enclosed. R=3 run was interrupted by us before completion due to growing basis/cost; partial log retained; no result claimed. Initial timed invocation interrupted before completing. Default reproduction runs only the three completed cases.
- `reproduce_v11.py`: exact rational Bernstein/Hausdorff weights for a synthetic four-atom spectral measure; positive weights and mass checked exactly. Floating point response sample error .777641 -> .0338122 for degrees 4 -> 64. No physical spectral data used. Finite-buffer routing for V10 reference optimum at 8000/16000 time intervals; maximum listed efficiency refinement difference 1.25e-6 (fraction), ledger residual 1.56e-14. Hypothetical source .9, collection .95, return .95, auxiliary .02 U. Direct-export model 55.5784407%; empty-start, no-terminal-credit capacity 4 (wall-equivalent dimensionless) 51.7818581%. All results are model benchmarks, not apparatus data. CSV retains full sampled ledger and storage trajectories.
- `v11_buffer_blueprint.pdf/png` and editable Python: new functional energy-return interface, no fabrication instructions. V9 and V10 device documents retained. Real focused optical field, material boundaries, particle transport and shielding, component qualification and measured loss budgets remain unverified.
- New local Python/NumPy/SciPy and exact Python rational arithmetic; no GitHub Actions, Deepnote, professional specialist solver, experiments, interval-certified quantum trajectories or formal proof-assistant certification. No actual hardware manufactured. New results do not independently certify the entire inherited manuscript.

**Global status: NOT CLOSED.** Full forward spatial nonlinear renormalized vacuum response and uniform lattice-to-continuum estimates, microscopic nonzero-charge interacting QED4, and physically qualified apparatus optimum remain open. No 100% overall claim.

---
## Historical V10 and earlier ledgers (retained)
# Cumulative V10 verification ledger — 2026-12-12 KST

## New analytical results (exact stated domains)
| Result | Verified domain | Remaining |
|---|---|---|
| Theorem 50.1 | Sharp pointwise free Maxwell energy concentration for bounded symmetric Fourier support, with exact saturating initial data and periodic approximation | Real source boundary data, pair creation and nonlinear depletion in the same physical geometry |
| Theorem 51.1 | Spatial continuum weighted trace-class state-dependent current, Lipschitz estimate, Fourier tail, relative-state-only local Maxwell coupling and constraints | Background-dependent vacuum current, uniform renormalization, global stability. No full vacuum coupling is implied. |
| Theorem 52.1 | Positive Euclidean spectral divided differences and a quantitative below-pole mismatch for the one-loop resummed response | Microscopic interacting QED4, UV/IR and higher-point/charged sectors |
| Proposition 53.1 | Exact modeled wall loss budget and target feasibility inequality for fixed source-port ledger | Real measured loss data, joint hardware feasibility, physically reachable optimum |

## Actual execution
- V9 authoritative cumulative ZIP extracted. All 55 manifest entries verified; original manifest preserved as `SHA256SUMS_v9_original.txt`. Historical calculation files, figures, code, V9 device spec and status retained. Inherited proofs and every prior integration not independently repeated. V1 stored-data verifier run again (`verify_v1_v10.log`).
- `reproduce_v10.py`, `spatial_v10.py`: local Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. Exact continuum Maxwell spectral propagation on four finite tori L=16,24,32,48, shell 1<=|k|<=2, unit initial electromagnetic energy, five sample times, extremizing and Gaussian weighted data. Maximum energy residual 7.78e-16; maximum divergence residual 5.56e-17; extremizer squared concentration ratio 1 to floating-point roundoff; Gaussian-weighted ratio 0.269899 at L=48. Finite torus benchmark, no particle production inferred. Free-field sharp R3 shell result proven analytically.
- Smooth spatially varying Wilson mean-field with fixed physical L=6, N=3,4,5 (a=2,1.5,1.2), m=1,q=.3,T=.5, dt=.025 plus N=5 dt=.0125. Same analytic smooth periodic generator sampled on each grid, separately normalized to initial EM energy 1. Relative sea energies .0004726733,.0009380163,.0013241902; refined .0013241832. Backreaction L2 difference from exact free lattice Maxwell .0009241691 at refined N=5. Maximum Gauss residual 2.58e-16, vector-field continuity residual 3.28e-19, energy drift 1.55e-9 (refined 5.55e-11). Final instantaneous positive occupation .0002018012 at refined N=5; not a free-out pair count or renormalized yield. No uniform-in-a result, no actual focused optical source coupled to this benchmark.
- One-loop illustrative q=6,m=1: L=136.213556495, three responses 15.4459443,21.1787782,32.6277321, positive second difference 5.71611999, evaluated minimum max error 1.429030. Analytic positivity obstruction independent of floating-point values. No general full QED no-go.
- `control_v10.py`: 629 coarse and 270 refinement amplitude-phase samples, mean-pair constraint >=1.5; best few reevaluated at 8000 time steps. Sampled candidate b=.212, phase=.244799568, mean pairs 1.503840725, net matter .999996300097, gross port .217926132385; hypothetical wall net .555784406615 with source .9, collection .95, return .95, auxiliary .02 U. Model coefficients chosen for sensitivity illustration, not hardware data. At 99% modeled wall efficiency, otherwise ideal reference-pulse requirements recovery .9971868148 or source .9978047106, not jointly sufficient. No global control proof or interval-rounded certification.
- `device_gate_v10.tex/pdf`: updated functional system verification supplement; existing V9 architecture retained. The mathematical benchmarks are separate, not an end-to-end optical QED simulation. Actual hardware dimensions, ratings, shielding and transport not specified or fabricated. No new fabricated component data.
- No professional external solver, GitHub Actions, Deepnote, experiment, or interval/Lean certification used. Analytic proof and numerical diagnostic evidence separated. The initial failed streaming-exec invocation did not create or execute a script; the replacement non-streaming execution completed. English manuscript compiled and new pages inspected; inherited proof content retained, not independent publication/priority certification.

**Global status: NOT CLOSED.** Full spatial nonlinear renormalized vacuum response and global stability, fully interacting nonzero-charge QED4, and real engineering-qualified device optimum are unresolved. No 100% overall efficiency or complete problem proof is claimed.

---
## Historical V9 and earlier ledgers (retained)
# Cumulative V9 verification ledger — 2026-12-03 KST

## V9 analytical additions
| Result | Established domain | Remaining |
|---|---|---|
| Theorem 44.1 | Positive-port work as positive variation of the exact finite-regulator energy path; explicit partition error; parametrized wall gross/net bounds | Outward-rounded numerical certificate, physical power conversion, finite-focus field and device optimum |
| Theorem 45.1 | Exact Wilson dispersion minimum under flat seam twists and sorted Pauli occupation minimum | Actual-pulse fixed-density reachability and physical device optimum |
| Theorem 46.1 | Exact finite prescribed-field Slater-state pair count law and ideal independent matched-pair thinning | Interacting higher-point statistics, real detector and transport response |
| Theorem 47.1 | Local finite-horizon nonlinear compensation of the growing-pole contribution from the prescribed history in the V6 continuum model, using its small-source solution map | Future nonlinear-current compensation, large-source global stability and spatial nonlinear continuum |
| Section 48 | Exact 1+1 plane-pulse Gaussian overlap and finite-gate integral | Finite-focus propagation, microscopic pair yield, coupled backreaction |

## Actual calculations and files
- Authoritative V8 ZIP extracted and all 40 manifest entries verified before modification. Inherited payloads except manuscript source/PDF, README, STATUS and manifest retained unchanged. Stored V1 diagnostic verifier executed and passed; previous full integrations and proofs were not independently repeated or formally verified.
- `blueprint_v9.py` executed before new calculations. `v9_blueprint.pdf/png` and `device_spec_v9.tex/pdf` specify S0–S9 functional interfaces, energy and collection budgets, independent protection requirements and acceptance gates. They are not fabrication drawings, operating instructions or evidence of a qualified facility/source. No physical dimensions, component ratings, transport or shielding claims are fabricated.
- `reproduce_v9.py` executed using local Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. Gross port sweep: 91 amplitudes in [0.10,0.46], 50 nominal feasible at mean pairs >=1.5, 2000 time steps. Best sampled b=.212. At this point 2000/4000/8000 midpoint steps and independent DOP853 direct positive/negative work integration. DOP853 N=3,a=m=q=1,T=20: pairs 1.50379693055925, matter energy 3.0076096056706394, positive work 13.801130784562059, returned 10.793521178891343, net matter eta .9999947650944758, gross port eta .21792372727043452, ledger discrepancy 7.638334409421077e-14. These are unrenormalized fixed-regulator prescribed-field port calculations, not optical or wall-plug measurements, not an exact continuous-control optimum. Analytic error formula is proved; no outward rounding.
- Same-pulse fixed-spacing volume and triple seam twist comparisons N=3,5,7,9, twist 0 or 1/2. Fixed physical side length L=3, N=3,6,9,12 with a=3/N; external-field only, no renormalized spatial nonlinear cutoff limit. Five carrier-phase perturbations. Maximum endpoint ledger discrepancy across refinement/volume/twist/spacing/phase runs 2.8892443992845074e-12; maximum spin norm residual 1.2434497875801753e-14. Count law evaluated by Bernoulli convolution; hypothetical collection efficiencies 1,.95,.8,.5; four independently specified hypothetical wall scenarios. No measured coefficients, actual transport, or photon radiation simulated.
- Source-free plane-pulse overlap quadrature at five delays: full Gaussian integral pi verified to below 1e-10, finite-gate error below 2e-6. No pair yield is inferred from overlap alone.
- `compensate_v9.py` executed finite-cutoff nonlinear Bloch/Maxwell ODE for K=12,24,48 at q=6,m=1,T=.25 and K=24 quadrature refinement 24->36 with tightened tolerance. Positive eigenvalue calculated for the actual quadrature linearization, left eigenvector relation checked. Uncorrected terminal unstable projections .0212348906,.0088722531,.0057020791; root-solved corrected magnitudes 1.354e-17,3.389e-20,8.200e-19 respectively; refined K=24 corrected magnitude 3.121e-18. These are floating-point root residuals of the finite quadrature ODE, not uncertainty bounds or future nonlinear stability tests; continuum finite-horizon theorem is analytic and relies on V6 solution-map theorem. q=6 is not physical electron charge.
- `plot_v9.py` generated figures. English cumulative manuscript 76 A4 pages, 31 references, four new theorems, exact plane-overlap derivation and numerical audit. Functional system design specification 3 pages. All newly affected pages and spec inspected after compilation; no unresolved refs or overfull boxes in final manuscript. No professional external solver, GitHub Actions, Deepnote, interval arithmetic, experimental work or formal proof-assistant certification used. All new calculations ordinary local numerical analysis. Full real-space focused coupled QED, engineering transport and facility verification not performed because required physical boundary and hardware data are unavailable and the full continuum theory remains unresolved.

**Global status: NOT CLOSED.** Remaining: arbitrary-source global homogeneous stability; uniform-in-spacing nonlinear inhomogeneous renormalized current and cutoff removal; microscopic non-Gaussian interacting QED4 at nonzero charge including UV/IR control; engineering-qualified finite-focus source, collection and apparatus-wide optimum. No claim of a 100% actual efficiency, fabrication-ready device or completed QED4 proof. No novelty or priority certification.

---
## Historical V8 and earlier ledgers (retained)
# Cumulative V8 verification ledger — 2026-12-03 KST

## New analytical work (restricted theory levels)
| Result | Established domain | Remaining |
|---|---|---|
| Theorem 38.1 | Global inhomogeneous bounded-data infinite-lattice Maxwell–Wilson covariance dynamics at fixed spacing; Gauss, local flux balance; factorial finite-volume locality estimate | Uniform-in-spacing nonlinear renormalized current, continuum global stability |
| Proposition 39.1 | Exact necessary and sufficient exponential moment cancellation for bounded retarded homogeneous linear resummed response with compact source; explicit source construction | Nonlinear cancellation, physical stable arbitrary-source response |
| Theorem 40.1 | Positive, local, covariant, unique clustering vacua with identical field-strength two-point and derivative-current data but different connected fourth cumulants | Counterexample lacks finite weighted QED charge budget; interacting microscopic construction remains open |
| Theorem 41.1 | Exact momentum-sensitive peak-field angular relaxation and strict actual-pulse energy separation | Actual fixed-density reachability, unrestricted optimum, quantized/spatial device |
| Proposition 42.1 | Exact-arithmetic error-envelope formulas for the actual finite-box one-parameter pulse-family optimum | Floating-point roundoff not enclosed; upper bound remains 1; no exact optimal pulse or device-wide optimum |
| Proposition 42.2 | Null-plane-wave exclusion and ideal two-wave field-scale benchmark | Finite focus, source, shielding, transport, collection, apparatus performance not certified |

## Executed diagnostics
- Authoritative V7 ZIP verified all 31 SHA-256 entries before modification. Mounted loose folders were not used. All inherited payloads except the manuscript PDF/source, README, STATUS and manifest were kept byte-identical. Stored V1 verifier executed; historical integrations and proofs were not independently rerun or formally verified.
- `blueprint_v8.py` executed before new simulation and produced editable source plus vector PDF and PNG. It is a conceptual experimental architecture, not fabrication drawings or evidence of an available Schwinger-scale source.
- `reproduce_v8.py` executed locally with NumPy 2.3.5, SciPy 1.17.0, Python 3.13.5. The 3D inhomogeneous mean-field test used a=0.8, m=1, q=0.3, T=0.30, localized divergence-free initial field, periodic Wilson vacuum. 3^3, 5^3, 7^3 boxes, dt=0.025, N=5 refinement dt=0.0125. Maximum difference on 15 local components for 5 vs 7 = 4.409756608730886e-6, N=5 dt refinement = 7.334154246418922e-8. Maximum Gauss error across principal runs and refinement = 5.418801683260342e-16, maximum continuity residual <4.4e-19, maximum total energy drift <2.48e-9. RK4 is not exactly unitary; trace-idempotency drift is not a matrix-norm certificate. No infinite-volume reference integration, no a->0 extrapolation.
- Six radial-cap examples computed by quadrature/root finding and dense trapezoid cross-check. For n=.01,T=2,Emax=.1,m=q=1, V7 ceiling 0.3929475958116502 -> V8 0.16284075302024872. These are upper ceilings, not improvements in actual efficiency, nor target-density feasibility.
- `control_v8.py` executed on fixed N=3, a=m=q=1, T=20, b in [0.10,0.46], 361 amplitudes, 4000 midpoint products, min pair number 1.5. Best sampled candidate b=.212: 1.5037892802849178 pairs, net matter rest efficiency 0.9999947652733057. Analytic time operator error bound evaluated as 0.0006616116068528623, amplitude-cell bound 0.005. Exact-arithmetic enclosure formulas evaluated in ordinary floating point give lower 0.9999312132494164, upper 1, and candidate pair-number lower formula 1.501490719020696. Not a rigorous rounded numerical certificate; not wall-plug/gross port efficiency. No physical realization.
- SI scale: E_S=1.3232854777399644e18 V/m, ideal cycle-averaged each-beam intensity at electric antinode 5.810139220481359e28 W/cm^2. Not a hard pair-creation threshold or real facility capability. Photon-assisted LUXE channel is not spontaneous vacuum production.
- No professional external solver, GitHub Actions, Deepnote, proof assistant, interval arithmetic or experiment used. New computations use standard local Python libraries. The analytic proofs and numerical diagnostics are distinct. No novelty or priority certification.
- 69 A4 pages, 30 inherited references, 3 new theorems and 3 propositions. Three-pass LaTeX compilation, final log no unresolved references or overfull boxes. All pages rendered; page mosaics and revised pages 59–69 visually checked. Historical code, results, source figures, logs and prior status retained; no duplicate prior manuscript PDF.

**Global status: NOT CLOSED.** Remaining: renormalized spatially inhomogeneous nonlinear continuum dynamics and large-source global homogeneous control; full interacting non-Gaussian QED4 at nonzero renormalized charge with UV/IR control; actual physical apparatus-wide optimum. No claim of 100% real efficiency or completion of QED4.

---
## Historical V7 and earlier ledgers (retained)
# Cumulative V7 verification ledger — 2026-12-02 KST

## New V7 analytical results
| Result | Established domain | Remaining |
|---|---|---|
| Theorem 33.1 | Strong W^{1,1} retarded inverse convergence; uniform C-to-C^1 operator convergence for large supercritical spectral cutoff | No stable all-frequency inverse or physical validity of the pole |
| Theorem 33.2 | Arbitrary-size continuous prescribed source: local homogeneous nonlinear continuum existence and uniqueness; C^1 continuation criterion; actual V5 cutoff trajectories converge in C^1 on every compact interval of continuum existence | Global bounds at arbitrary source strength, actual existence radius for physical charge, spatial nonlinear response |
| Theorem 34.1 | Exact transverse spatial linear continuum retarded response, finite propagation, spectral cutoff convergence in Sobolev spaces; periodized infinite-volume symbol on T^3 | Full longitudinal or nonlinear response, actual finite-volume polarization, microscopic stability |
| Theorem 35.1 | Derivative-current spectral measure sigma^2 lambda; Gaussian mixed Wightman convergence and exact two-point current Ward budget | Microscopic charged operator and interacting current spectral estimates |
| Proposition 35.2 | Positive local covariant two-point counterexample with different connected four-point functions | Example lacks unique clustering vacuum; not interacting QED |
| Theorem 36.1 | Exact capped angular relaxed optimum with peak field and/or quadratic exposure constraint; strict actual-control gap; inverse resource bound | Exact actual pulse optimum and feasibility; spatial and quantized device controls, wall-plug costs |

## New calculations and provenance
- Authoritative V6 ZIP: all 26 SHA-256 entries passed prior to modifying. Mounted loose-folder copies are not used. Inherited stored V1 numerical verifier passed; historical integrations and all prior proofs were not independently rerun or rederived.
- `reproduce_v7.py` executed locally with standard NumPy/SciPy and DOP853. Full stdout retained in `run_v7.log`; `results_v7.json` records exact environment, six trajectories, refinement, capped optimization and algebraic spectral examples. No professional external solver, GitHub Actions, formal proof assistant, interval arithmetic, lab experiment or microscopic interacting QED simulation used. The ODE and scalar quadratures do not require a professional external solver.
- Fixed-counterterm model: m=1, q=6, T=.25, prescribed source .02 sin^6(pi*t/T). K=8,12,24,48,96,192 all supercritical; final E respectively .056067848228267006, .01899279211213894, .01245038047242729, .01131892241187625, .011063913911458598, .0110015201265613. Across principal runs maximum sampled energy ledger residual 1.0988618750840058e-11; maximum spin norm residual 3.985700658404312e-13. At K=96, maximum sampled field difference under simultaneous quadrature and time-tolerance refinement 3.9880692498384107e-10. No independently integrated nonlinear continuum trajectory or numerical lifespan certificate. Analytic convergence applies on the continuum existence interval; numerical trend by itself is not a proof that this particular entire sampled interval is inside it. The illustrative source does not vanish in an initial neighborhood; no classical smoothness conclusion requiring that condition is inferred for this example.
- Capped angular bound: m=|q|=1, n=.001, T=.5, Emax=2 gives 72.5011128261% versus V5 93.3682218869%. For n=.001, T=2, Emax=.1 gives 67.3470395328% versus V5 95.8059559660%. Values are relaxed upper ceilings, not measured efficiency or achieved pulse. Field exposure is integral E^2 dt and not supplied energy. No target-density feasibility claimed.
- Quantum spectral derivative examples are toy atomic measures; no actual microscopic spectral density inferred. Exact current spectral implication is for the stated positive transverse channel with operator derivative relation and charge normalization, not a proof of those hypotheses for QED4. The direct-sum counterexample fails clustering and only disproves sufficiency of the explicitly listed two-point/local identities.
- Mathematical proofs are analytic, numerical residuals are ordinary floating point, not certified enclosures. No novelty or priority certification. Earlier theorem scope labels are retained, not independently endorsed as formal verification.
- 61 A4 pages, 30 inherited bibliography entries; five new theorems and one proposition. Final LaTeX compilation three passes; no unresolved references or overfull warnings in final log. All 61 pages rendered at 72 dpi and reviewed as page mosaics; new trajectory figure has caption, legend and labeled axes. Complete original source figures, historical code/results/logs, V7 code/results/figure, README and status included, no duplicate old manuscript PDFs.

**Global status: NOT CLOSED.** The three unrestricted remaining obligations are large-source global and spatially nonlinear renormalized continuum evolution with physically controlled stability, full non-Gaussian interacting four-dimensional QED with nonzero charge, and exact physically realizable apparatus-wide maximum efficiency. V7 gives a genuine actual-cutoff convergence theorem within the homogeneous interval of existence and the other precise results above; no claim of 100% physical efficiency or full problem resolution.

---
## Historical V6 and earlier ledgers (retained)
# Cumulative V6 verification ledger — 2026-12-01 KST

## New V6 results and exact scope
| Result | Established analytical domain | Remaining |
|---|---|---|
| Theorem 29.1 | Homogeneous resummed one-fermion-loop linear continuum inverse; negative Landau pole residue and positive continuum; W^{1,1} retarded kernel; uniform finite-time convergence of supercritical linear cutoffs | No stable all-frequency inverse; not interacting QED |
| Theorem 29.2 | Exact V4 current minus its linearization has a smooth causal limit C^2 -> C, including a quadratic Lipschitz estimate by radial oscillatory integration | Uniform nonlinear cutoff solution convergence not established |
| Theorem 29.3 | Small-source homogeneous zero-history nonlinear continuum forward equation on any fixed finite interval; C^1 mild solution, smooth classical solution for smooth initially flat source; exact original work identity | Quantitative physical smallness radius, large-source/large-time existence, spatially varying coupled equations and interacting photon response |
| Theorem 30.1 | Positive Lorentz covariant local generalized-free field strength constructed from weighted spectral convergence; all Gaussian Wightman moments converge; endpoint defects distinguished | Microscopic positivity, spectral bounds, connected interacting correlations, charged fields, stress and Ward vertices; not interacting QED |
| Theorem 31.1 | Explicit positive energy-density margin beyond the V5 sharp angular relaxation for all homogeneous real integrable pulses of fixed positive density and duration | Exact unrestricted optimum, sharper quantitative gap, physical control and collector costs |
| Proposition 31.2 | Convergent limiting global grid optimization in specified compact smooth pulse classes with finite nets | No finite-device global search performed; no certified numerical exact optimum |

## Execution and audit
- Input authoritative V5 ZIP: all 23 SHA-256 entries passed. The separately mounted V5 folder was incomplete (14 files absent, two figure PDFs mismatched); it was not used as authoritative input. The ZIP was unpacked into the V6 folder, and verified figure originals and cumulative code/data were retained. Inherited V1 stored-data verifier passed. Earlier proof arguments and numerical integrations were not all independently recertified or rerun.
- New `reproduce_v6.py` run locally; environment and data in `results_v6.json`, full stdout in `run_v6.log`. No GitHub Actions, external professional solver, formal proof assistant, interval arithmetic, laboratory experiment or microscopic interacting QED simulation. No actual nonlinear continuum trajectory was integrated; nonlinear existence is an analytical argument.
- Illustrative m=1, q=6 (not physical electron charge): Q_L=11.671056357303573, kappa=3.430185280030626, continuum spectral mass=2.430185280030625. Mass identity residual 8.88e-16; six direct/reconstructed inverse-factor comparisons max 2.132e-14; five timelike real boundary checks max 2.385e-13. These are observed floating-point discrepancies, not certified enclosures.
- Explicit gaps at six V5 examples. For n=.001,T=.5,m=1, Delta_6=1.5385796959624242e-25; fractional ceiling decrease 6.70638030201964e-23. This is a positive conservative mathematical margin; not measured or practically significant efficiency improvement. The toy atomic measures test compactification only.
- The exact retarded linear pole is not removed. The small-data solution is not a positive-energy stability theorem, may require extremely small sources and is not a proof that the semiclassical all-frequency resummation is physically valid. No numerical epsilon_T is claimed. General large-source, nonlinear cutoff-sequence convergence, spatial dependence and full interacting QED4 remain unsolved.
- PDF: 52 A4 portrait pages, 30 references, five new theorems and one proposition. Compiled three times; no overfull/undefined-reference warnings. Rendered all pages and reviewed page mosaics. Earlier source figures and all prior code/data retained; no redundant prior manuscript PDFs in archive.

**Global status: NOT CLOSED.** A genuine additional nonlinear continuum forward sector is constructed analytically, but the three original unrestricted goals remain unsolved. No claim of 100% physical efficiency or complete interacting QED4.

---
## Historical V5 ledger (retained)
# Cumulative V5 verification ledger — 2026-12-01 KST

## V5 analytical results and scope
| Result | Established domain | Remaining |
|---|---|---|
| Theorem 25.1: nonlinear forward existence and work identity | Given-source homogeneous Dirac-sea/Maxwell system with fixed finite canonical momentum cutoff, nonzero electromagnetic inertia; exact work identity; positive-energy bound below the unique critical cutoff; positive real linear growth eigenmode above it | Cutoff-uniform estimates and general renormalized inhomogeneous continuum initial-value problem. Critical cutoff differential-algebraic compatibility is not classified. |
| Theorem 26.1: weighted spectral compactification | Positive transverse spectral amplitudes; necessary and sufficient one-point bound for relative local compactness, unique representation, exact IR and UV defect criteria, examples with divergent bare-charge mass and finite amplitude | Derive microscopic uniform bound, positivity, absence of defects, Ward/stress/vertex and higher correlation and charged-sector limits. Not a construction or triviality proof for QED4. |
| Theorem 27.1: exact angular relaxation | All real integrable homogeneous external-field pulses of fixed finite duration with free in/out states; unique radial relaxed minimizer at fixed positive density | Exact reachable optimum for actual Dirac control, nonhomogeneous or quantized control. |
| Theorem 27.2: strict gap of actual-control infimum | Uniform holomorphic continuation and normal-family compactness rule out even a minimizing sequence reaching the relaxed energy; feasible density with at least one finite-energy pulse | Quantitative size of the additional gap and exact physical optimizer. |
| Proposition 27.3: minimizer existence | Compact real L1 pulse class, fixed positive density feasible with finite energy | Evaluate the optimum, choose physical constraints from source and collector, include radiation and total energy costs. |

## Reproduction and provenance
- Input: V4 ZIP, all 20 payload hashes verified before modification. Inherited V1 stored numerical verifier passed. All V1–V4 proofs are preserved but not independently recertified, and earlier integrations not all rerun.
- V5 new script run twice locally; final script uses NumPy trapezoid integration. Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. No GitHub Actions, external professional solver, formal proof assistant, interval arithmetic, experiments or full quantum field simulation claimed.
- Angular relaxation: six density/time examples with dimensionless m=1. Bracketed scalar root, split quadrature, independent uniform-mesh integration. n=0.001, T=0.5 gives Pauli 97.253650%, V4 97.116922%, V5 relaxed 93.368222%. At the V4 sampled n=0.275754940306 and T=2, V5 relaxed 54.244908%. These are ceilings, not achieved efficiencies. Actual fixed-time homogeneous pulse supremum is strictly lower when feasible. Maximum observed independent energy quadrature difference 4.45e-16, not a certified error bound.
- Forward nonlinear example: m=1, q=6, K=2, prescribed source 0.2 sin^6(pi t/2), t in [0,2]. q is an illustrative strong coupling, deliberately not the physical electron charge. Critical K=5.875357112338, inertia at K=2 is 0.593621862146. Refined work residual 4.43e-15, norm-squared residual 1.14e-13, final E difference under refinement 3.64e-13. Final E is nonzero; this is a forward energy-ledger example, not an out-state pair-efficiency calculation. Supercritical exponents are scalar linear roots, not nonlinear trajectories.
- Fixed canonical counterterm matches the V4 prescribed-history continuum functional by a translated-ball boundary estimate, but is not a general gauge-covariant inhomogeneous regulator. The V5 energy coercivity cannot hold uniformly as K tends to infinity at fixed q. No new physical term was added.
- Weighted spectral examples are explicit atomic measures used only to test the analytical formula, not QED photon data.
- Manuscript: 43 A4 portrait pages, 27 bibliography entries, 4 new theorems and 1 new proposition, cumulative V1–V5. LaTeX compiled three times after final edits without unresolved-reference or overfull warnings; all 43 pages rendered and page mosaics inspected. Current slim archive keeps one cumulative manuscript PDF, LaTeX, source figures and all earlier code/data.

**Global status: NOT CLOSED.** Original unrestricted nonlinear continuum forward problem, nonzero-charge interacting 4D continuum QED, and physical device optimal efficiency remain unsolved. V5 solves the specified finite-cutoff forward problem and exact angular relaxation, not the full original targets. No claim of a quantified 100% resolution, experimentally achieved 100% efficiency or publication-level independent verification.

---
## Historical V4 ledger (retained)
# Cumulative V4 verification ledger — 2026-11-30 KST

## New results and exact scope
| Obligation | V4 advancement | Remaining |
|---|---|---|
| Nonlinear renormalized continuum backreaction | Theorem 21.1: homogeneous prescribed-history current and energy, uniform O(K^-1) and O(K^-2) UV tails, C^4 local Lipschitz and exact work identity. Proposition 21.2: continuum inverse-source solution and cutoff-source error. Linear normalization agrees with V3 dispersion. | Arbitrary given-source coupled PDE, nonhomogeneous backgrounds, closed lower-regularity estimates. The linearized Landau pole obstructs a globally polynomially bounded differentiable causal solution map for this fermion-loop resummation. No general full-QED no-go. |
| Fully interacting 4D quantum UV | Theorem 22.1: exact positive transverse spectral mass budget, cutoff tail, subsequential two-point compactness under uniform bare-charge bound. | Microscopic proof of positive canonical spectral representation, bare-charge or spectral estimates, infrared normalization, higher-point/charged/stress/vertex convergence. No nonzero-charge interacting continuum construction. |
| Physical efficiency | Theorem 23.1: uniform finite-duration energy gap above the Pauli minimum for all homogeneous external Dirac pulses at fixed positive density. | Exact reachable optimum; nonhomogeneous/quantized control and actual source/collector/loss specifications. No 100% at fixed positive density for free-out rest-energy efficiency; V3 fixed-box supremum remains a separate result. |

## Independent V4 numerical execution
- Dimensionless m=q=1, u(t)=2 sin^6(pi t/2), T=2. Five canonical cutoffs K=4,8,16,32,64; composite radial/angular Gauss-Legendre quadrature and DOP853 integration. These are selected benchmark inputs, not apparatus specifications.
- K=64 at t=0.73: J_K=0.4880271209016558; U_K=0.08627107326728144. Finite cutoff, not extrapolated exact limit. Nonzero finite canonical odd-boundary term included in work identity.
- Maximum algebraic work residual 4.45e-16; maximum independent central-difference derivative disagreement 1.11e-6; max norm-squared residual 1.08e-10. K=32 refinement differences in current and energy 3.48e-10 and 5.79e-10. Ordinary floating point, not certified intervals; analytic tail orders proved without numerical fit. No explicit numerical C for the asymptotic tail is claimed.
- K=64 sampled out density 0.275754940306; energy 1.525537057109; rest-energy/net-matter efficiency 36.1518507887%; evaluated new bound at this density 54.7130565221%, NOT optimum or certified full integral.
- Toy positive spectral measure test only, not a calculation of interacting QED. No experiments or external solver execution. Local Python/SciPy sufficed; versions captured in JSON. No GitHub commits or Actions claimed.
- V3 input ZIP verified against all 17 listed SHA-256 hashes; inherited stored numerical-data verifier passed. V1-V3 computations and all inherited proofs were not independently re-executed or re-certified in their entirety.
- PDF: 36 A4 portrait pages; 26 bibliography entries; successful LaTeX compilation without unresolved references or overfull boxes; rendered all pages and visually reviewed page mosaics. Current archive retains cumulative manuscript and all inherited executable code/data plus V4, not earlier redundant PDFs or ZIPs.

**Global status: NOT CLOSED.** New theorems are analytical results in their explicitly stated domains; no claim of complete interacting QED or exact device optimum. The original three unrestricted targets remain as specified above.

---
## Historical V3 ledger (retained)
# Cumulative V3 verification ledger — 2026-11-28 KST

V2 ZIP SHA-256: all 14 payload entries verified. V1 stored-data verifier passed. V3 code executed anew, including six pulse durations, tolerance refinement, five polarization quadratures, and analytic locality-majorant evaluation. No external solver or measurements. V1/V2 full numerical integrations not rerun; inherited proofs are retained, not independently recertified in their entirety.

## Nine-task current status
| Task | Established at its stated level | Remaining |
|---|---|---|
| 1. Gauge invariance / renormalization | Bare and renormalized action, Ward identities, external Hadamard framework, one-loop transverse spectral response | Nonzero-charge interacting 4D UV limit, boundary counterterms |
| 2. Inhomogeneous pair production | Bogoliubov trace, exact constant/Sauter benchmarks, smooth free-endpoint external cutoff limit | Nonfree endpoints, nonperiodic infinite-volume profiles, fully interacting detectors |
| 3. Crossover | Exact Sauter/finite-pulse results and threshold selectivity | General dressed profile-specific crossover |
| 4. Vacuum polarization / birefringence | One-loop weak-field probe, exact one-loop dispersion, spectral cutoff error | Strong-background nonlocal probe and apparatus calibration |
| 5. Backreaction | Finite lattice global equations, conserved ledger, positive-energy regulated causal linear continuum response | General renormalized nonlinear given-source Maxwell–Dirac existence and matching; one-loop all-frequency stable route obstructed |
| 6. Conservation / Ward | Exact finite-lattice charge, Gauss and energy; transverse response; local gauge quantum infinite-volume dynamics | Continuum interacting stress and vertices |
| 7. Theory-level separation | External/mean-field/full quantum distinctions; finite-lattice and local quantum limits | Device-specific quantized photon and depletion errors |
| 8. Efficiency | Pauli bound; V2 net-work supremum; V3 positive source-port work supremum 1 in fixed finite periodic Wilson lattice | Fixed density, finite time, physical source, wall-plug, radiation and extraction optimum |
| 9. Limits / observations | External smooth cutoff/Bloch density; fixed-spacing quantum local thermodynamic limit; regulated linear spectral error | Spatial UV at fixed nonzero charge, nonlinear coupled limit, interacting state and detector calibration |

## V3 exact analytical additions
- Theorem 17.1: positive-energy spectral realization at finite S with c_S>0, globally solvable causal homogeneous linear backreaction; explicit Euclidean response cutoff error. This is a response regulator, not a general microscopic UV regulator.
- Theorem 17.2: unique simple one-loop Landau zero with exact logarithmic remainder; polynomially bounded retarded solution for every compact source is impossible for that resummed kernel. NOT a no-go for full QED.
- Theorem 18.1: infinite-volume fully quantum compact-U(1) local even-observable dynamics at fixed spatial spacing. Explicit short-time local Dyson majorant, standard Lieb–Robinson uniformity; Gauss preservation. No arbitrary B(H) point-norm continuity, uniqueness of vacuum or a->0 assertion.
- Theorem 19.1: positive source-port unit-efficiency supremum for a fixed finite periodic Wilson lattice, with W_return=O(1/T), pair and net matter energy errors O(1/T^2); no radiation or apparatus extraction modeled.

## Numerical V3
- Six runs T=20,40,80,160,320,640; N=3 per side, 27 momentum modes, m=q=a=1, dimensionless. Highest positive-work efficiency 0.955927195236; pairs 1.999902055039; positive work 4.184214164019; returned work 0.184410053940.
- Maximum absolute ledger residual 1.049623e-10; maximum final spin norm residual 3.447242e-12; tighter-tolerance difference at T=80 3.699440e-07 in positive-work efficiency. Max difference in Feynman/spectral integrals 1.345497e-12; all assertions passed. Ordinary floating point, not certified interval computations. Locality numbers evaluate the analytic bound, not a many-body simulation.
- Model choices: fixed spatial Wilson regulator, homogeneous source, periodic spinors, classical Maxwell source port, smooth-enough sin^4 envelope, illustrative physical alpha. No user-specified apparatus or measured data; no external solver needed. Local code uses SciPy.

**Global NOT CLOSED.** Remaining principal mathematical obligations: nonlinear renormalized continuum initial-value/cutoff convergence, nonzero-charge fully interacting 4D spatial UV construction (including states and Ward/stress/vertex limits), and full device-level optimality for specified engineering constraints. V3 proves specific subcases and an obstruction to one proof route, not resolution of the general tasks.

---
## Historical V2 ledger (unchanged)
# Cumulative V2 verification ledger — 2026-11-27 KST

V1 archive: all 13 original SHA-256 entries verified before editing; existing V1 numerical-data verifier passed again. V2 adds four analytical theorem/proposition results and independent numerical runs. No external solver, experimental data, or interval-arithmetic certification is used.

| Requested task | Established within stated assumptions | Remaining exact obligation |
|---|---|---|
| 1. Gauge invariance and renormalization | Classical action, lattice gauge invariance, one-loop charge renormalization, prescribed smooth background Hadamard renormalization from established theory | Interacting nonzero-charge 4D ultraviolet construction; device boundary counterterms |
| 2. Inhomogeneous pair creation | Nonlocal Bogoliubov functional; Schwinger and Sauter results; V2 all-order off-diagonal regularity, energy-weighted HS and trace limits on T^3 for smooth backgrounds extending smoothly by zero in time | General nonfree endpoint polarizations, nonperiodic infinite-volume spatial profiles, fully interacting detector observables |
| 3. Crossover | Sauter crossover, finite-pulse weak expansion, kinematic multiphoton thresholds; V2 coherent threshold resonance | General profile-specific dressed nonlinear crossover, no universal sharp threshold |
| 4. Polarization and birefringence | One-loop transverse vacuum polarization, weak-field birefringence and phase response | General strong-field nonlocal probe solution and apparatus calibration |
| 5. Backreaction | Finite-lattice global Maxwell–Dirac conservation, homogeneous and inhomogeneous V1 numerics; prescribed-background inverse source via renormalized current; V2 fixed-spatial-lattice quantum electric-flux cutoff removal | Uniform subtracted nonlinear current/stress estimates, given-source coupled continuum solution, spatial quantum cutoff removal |
| 6. Conservation and Ward | Regulated local charge/Gauss/energy, gauge-link covariance, V2 gauge-preserving quantum compression; prescribed-background renormalized Ward identities with cited framework | Continuum interacting stress/vertex convergence and exact interacting Ward identities |
| 7. Model separation | Duhamel bounds, external/semiclassical/quantum separation, V2 explicit flux cutoff bound | Device-specific photon-fluctuation/depletion error |
| 8. Efficiency | Pauli lower energy bound; V2 constructive supremum 1 for fixed periodic finite box, smooth external pulse, unbounded duration, net matter work; numerical 99.456303% at 343 momenta | Total positive source work, radiation/extraction costs, finite-time or finite-density apparatus optimum. No claim of actual 100% device efficiency |
| 9. Limits and observation | V1 fixed-spacing homogeneous thermodynamic theorem; V2 prescribed-field continuum scattering cutoff and spatial-periodic-cell thermodynamic density; quantum electric-flux cutoff at fixed spatial lattice | Coupled continuum matching and existence, interacting full spatial/UV and infinite-volume limits, actual detector calibration |

## V2 analytical closures
- Theorem 13.1: all-order off-diagonal smoothing, energy-weighted Hilbert–Schmidt convergence and out-observable convergence for smooth time-compact external potentials on a fixed T^3.
- Proposition 13.2: Bloch thermodynamic density for spatially periodic external pulses.
- Theorem 14.1: removal of quantum electric-flux compression at fixed spatial lattice, with explicit Dyson-series tail and Gauss invariance.
- Theorem 15.1: constructive net-matter efficiency supremum one at fixed periodic finite volume. This is a limiting control sequence, not finite-duration saturation or complete source-to-detector efficiency.

## Numerical verification
- V2 spinor integration: 343 momenta, 4 pulse durations, 1 cutoff refinement (729 momenta) and 1 tolerance refinement. All assertions passed. Norm residual <=1.12e-10 in principal runs. At duration 80: N=2.0107409492554242, W_m=4.043466096707337, eta=0.9945630314016011.
- V2 gauge quantum test: one square plaquette, one spinless fermion, static neutral background, exact Gauss basis. 6 cutoff levels and reference R=12. All assertions passed. Maximum energy residual 7.22e-16. Reference analytical norm tail <=1.88e-11 (exact evolution truncation error only; floating-point exponentiation is not interval-certified).
- V1 results were checksum verified and their stored diagnostics rechecked; V1 numerical integrations were not rerun during V2.
- PDF: 23 A4 portrait pages, 23 references, LaTeX compiled successfully with no unresolved references or overfull boxes. All pages rendered and visually inspected; page text-block check found no overflow.

**Global status: NOT CLOSED.** The three principal remaining obligations are the general coupled renormalized continuum problem, fully interacting nonzero-charge four-dimensional QED construction, and total-system optimal conversion under actual device constraints. These are not replaced by weaker propositions.

## Final V3 document preflight
- 30 A4 portrait pages, 25 bibliography entries. Successful LaTeX build, no overfull boxes or unresolved references in final log. All pages rendered, page mosaics inspected, changed last nine pages rerendered; extracted text bounds inside page. ZIP payload includes current PDF/LaTeX, inherited and new reproduction code/results, status and checksums; build intermediates excluded.
