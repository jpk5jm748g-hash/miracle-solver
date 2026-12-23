# Verification status — V1 (2026-11-24 KST)

| Interface | Status | Evidence / exact remaining condition |
|---|---|---|
| Microscopic Hamiltonian | Defined | Gauge-covariant Pauli-level model; actual electronic surfaces and spin tensors require chosen molecule. |
| Spin probability ledger | CLOSED in stated model | Positive flux theorem; analytic conservation; numerical terminal residual <= 3.34e-16. |
| Maximum magnetic target yield | CLOSED in stated two-level model | Backward envelope identity; invariant singlet saturates for each pressure schedule. |
| 100% selectivity | CLOSED in synthetic cancellation model | Competing jump annihilates state. No claim for unmeasured molecules. |
| 100% asymptotic yield | CLOSED conditionally | Invariant target subspace, zero escape/unwanted rates and divergent integrated target hazard. |
| Pressure response | CLOSED as model identity | IUPAC activation-volume integration; cavitation equations specified but no bubble calibration. |
| Acoustic optimum | ANALYTIC ENCLOSURE | 18,180 control nodes; exact-arithmetic bound evaluated in float64; interval roundoff not certified. |
| Gaussian MD transform | CLOSED equilibrium identity; numerical test PASS | Reduced two-site BAOAB; not an atom-specific potential or finite-separation homogenization proof. |
| Factorial interaction | PASS synthetic | Four arms; no empirical evidence of positive synergy. |
| Reactor transport and energy | FORMULATED | Stoichiometric and control-volume balances; measured field, flow, chemistry and power not available. |
| Experimental validation | PROTOCOL / NO DATA | CSV and analysis script; no laboratory results supplied. |
| Real-molecule maximum yield and efficiency | OPEN | Requires reaction selection, calibrated rates/couplings, uncertainty bounds, reactor and experimental results. |

All numerical tests are reproducible checks, not independently peer-reviewed experimental findings.

# V2 extension — 2026-11-25 KST

| Interface | Status | Evidence / exact remaining condition |
|---|---|---|
| Full spin-space yield envelope | CLOSED in scalar-channel model | Arbitrary finite nuclear dimension; exact deficit identity. |
| Invariant full spin support | CLOSED as criterion | Q C P and Q G P vanish; physical differential hyperfine control requires measured operators and realizability. |
| Hamiltonian leakage robustness | CLOSED in block-preserving dissipator class | Quadratic bound; tested 16-dimensional synthetic model. |
| Global sinusoidal optimum | CLOSED as model-specific numerical enclosure | [0.9568798656974, 0.9568809811227]; 18,180 nodes, outward rounding + analytic Simpson/interpolation bounds. IEEE-754 basic arithmetic contract. |
| Finite-rate Gaussian kinetic handoff | CLOSED in specified harmonic Cox model | Exact lognormal covariance and Jensen bound <1.498/lambda, uniform instantaneous-rate limit. |
| Dynamic Gaussian simulations | PASS diagnostics | Six runs; 4096 paths each, 1000 or 2000 steps. Left-point hazard error not interval-certified. |
| Conditional recirculation | CLOSED as theorem | Y >= [1-(1-d0)^n]/(1+gamma); physical per-pass lower/upper bounds not supplied. |
| Real molecular electronic structure and kinetics | OPEN | No chosen and calibrated reaction, no electron structure surfaces, no complete measured spin tensors, reaction channel ledger or escape rate. |
| Cavitation, reactor and exergy | OPEN | No validated nonlinear bubble dynamics, geometry-specific transport, separation recovery or apparatus power data. |
| Experimental validation | OPEN | Protocol retained, no measurements. |

The V2 interval result supersedes the V1 floating-point-only acoustic certificate for that same instantaneous sinusoidal model. Neither interval certificate applies to a real chemical synthesis without an independently validated model handoff. No evidence of 100% energy efficiency is claimed.

# V3 extension — 2026-11-25 KST

| Interface | Status | Evidence / exact remaining condition |
|---|---|---|
| Literature molecular reference | SELECTED | Py--DMA, simplified published isotropic 18-nucleus hyperfine groups from DOI 10.1063/1.4821817. Not a new electronic structure calculation; no measured rates or full tensors imported. |
| Quantum group decomposition and spectral integral | CLOSED in specified independent-radical equal-rate model | 1,572,864 total dimensions; exact representation; 93 fields x 5 rates computed, independent 24-dimensional direct check max 4.45e-16. Float eigensystems and sums not interval-certified. |
| Continuum magnetic control | ANALYTIC ENCLOSURE | Rate monotonicity and interpolation remainder <= .000968 for k=1 on .25 mT grid. Indicative interval [.9486828955,.9496508956] excludes floating-point eigensolver/summation uncertainty. |
| State-averaged fast-reaction theorem | CLOSED in stated model | M2=.0868009956 ns^-2; equal rates, no escape, initially mixed nuclei and common uniform Zeeman field. Physical feasibility and Markovian validity of very high rates OPEN. |
| Nonlinear bubble work balance | CLOSED as model identity | Incompressible spherical polytropic bubble; exact acoustic work = stored change + viscous dissipation. Four illustrative water-property tests, max scaled residual 1.71e-12; integration not interval-certified. No actual solvent/bubble chemistry calibration. |
| Generator uncertainty transfer | CLOSED as theorem | CPTP absorbing flag trace distance and uniform error to recirculation theorem. Actual parameter/model errors must be supplied. |
| Chemical product yield | OPEN | Py--DMA singlet branch is not a demonstrated isolated synthesis product. Choose target chemical product, independently determine reaction PES, nonadiabatic transitions, branching rates, escape/recycle losses, preparation and separation recovery. |
| Reactor/cavitation/exergy | OPEN | Validated coupled bubble chemistry, acoustic/magnetic fields, solvent properties, residence-time distribution and electrical input/output remain unsupplied. |
| Real chemical experiments | OPEN | No new experimental measurements; preserved prospective intake template. |

V3 numerical values are simulations and not evidence of 100% physical yield or energy efficiency. The prior V2 synthetic sinusoidal enclosure is preserved and remains distinct from V3's illustrative Py--DMA grid result.

# V4 consolidated extension — 2026-11-26 KST

| Interface | Status | Evidence / exact remaining condition |
|---|---|---|
| V3 archive integrity | PASS | Original 38-file archive SHA-256 checked before extension; duplicate theorem label corrected in source. |
| Simplified Py--DMA continuous magnetic optimum | CLOSED under binary64 contract | Exact dyadic construction and integer residual checks on all 93 fields, polar-factor and positive-sum bound. [.94868189,.94965190] includes arithmetic and continuum error for the specified equal-rate box. |
| Neutral molecule graph, valence electronic structure | EXECUTED, approximate | Actual structures; separate Hückel graph and YAeHMOP extended Hückel calculations. No correlated charged or excited-state surfaces or spin tensors. |
| Atomistic MD | PASS diagnostics | Neutral all-atom MMFF fixed topology, 1 ps per molecule and step size; no reactive, solvent, or spin-dependent atomistic model. |
| Independent ab initio calculation | OPEN | DFT engine absent; eight PBE0 input decks generated, not run. Need convergence, solvent, excited/charged surfaces, reaction pathways, coupling and validated rates. |
| Reaction-path optimization | CLOSED as conditional theorem | Marcus optimum for fixed lambda, coupling and T with affine driving force; no calibrated solution parameters. Isotope bound applies only to specified scaling. |
| Thermochemical bubble | CLOSED as balance identity; numerical diagnostic PASS | Reversible synthetic isomers with heat feedback, scaled ledger residual <=3.30e-13. No violent collapse or real solvent chemistry. |
| Ring transport | CLOSED as finite compartment mass identity; diagnostic PASS | 24 periodic cells with one-way prescribed detrended periodic temperature; residual <=1.34e-15. No calibrated three-dimensional or two-way reactor thermal model. |
| Isolated product and exergy target | CLOSED as sufficient loss-budget and interval criteria | Physical attainment requires verified flux inequalities, complete material and exergy ledger, and simultaneous calibrated bounds. |
| Prospective batch intake | PASS synthetic exact-rational tests | Empty measured-data CSV returns NO_MEASUREMENTS. |
| Real synthesis, actual reactor, 100% performance | OPEN | Stable target molecule not specified, no measured kinetic pathway or calibrated real reactor data, no experimental mass/exergy intervals. The optical spin reference is not a synthesis product. |

No experimental records fabricated. V4 closes the listed mathematical submodel interfaces and adds executed model calculations, not the full physical synthesis objective. Independent ab initio and experiment remain open. All previous numerical inputs and figures retained unless superseded explicitly; sole authority manuscript is V4.

# V5 extension — 2026-11-27 KST

Parent verification: all 60 SHA-256 entries in the original V4 ZIP passed before modification; the separately mounted subset was not used as the authority. The parent verification transcript is retained in results/v4_parent_manifest_check.log.

| Interface | Status | Evidence / exact remaining condition |
|---|---|---|
| Identified stable chemical product | SELECTED | Pivalaldehyde from di-tert-butyl ketone photolysis; primary literature DOI 10.1016/0009-2614(83)87287-X establishes magnetic product-yield response, not acoustic response or unit recovery. |
| Candidate chemical network | CLOSED as stoichiometric identity | Six columns conserve C, H, O exactly; not exhaustive kinetics. Desired isobutene coproduct is not a second consumed feed equivalent. |
| Molecular handoff | PASS fixed-topology diagnostic | Nine graph structures and initial coordinates; four isolated neutral species at two time steps. Not a solution-phase or reactive trajectory. |
| Independent DFT and reaction surfaces | OPEN | 19 PBE0 endpoint input files prepared; none executed. PySCF installation failed, no available DFT engine. Ground/excited state and nonadiabatic reaction path, hyperfine, solvent and activation free-energy bounds missing. |
| Physical solid-torus finite-volume formulation | CLOSED as balance identity | Explicit Jacobian, physical cell volumes and conservative face flux. Actual geometry, pressure, temperature, solvent bubble distribution, flow, and reactive boundary data not supplied. |
| Three-dimensional finite graph | CLOSED as specified model | 156 cells, 627 states, integer row-stochastic transition, exact rational Poisson interval for four corner controls, internal max interval width <4.21e-36. Constructed dimensionless rates, no measured target kinetics. |
| Global time/state-varying control | CLOSED to stated tolerance in specified graph | Exact rational residual certificate for b,a in [0,1], open-loop and feedback. Global recovered yield in [0.669195974127306718,0.669195977245969506]. Not a physical control optimum. |
| Actual solvent cavitation and chemistry | OPEN | Need solution-phase spin-resolved rates, measured acoustic field and bubble population, heat and mass exchange and calibrated physical transport. V4 synthetic bubble cannot be reused as a measured solvent field. |
| Error transfer to a physical projection | CLOSED as conditional theorem | Exact total variation residual bound; no validated numerical bound on physical projection residual provided. |
| Recovery and factorial metrology | CLOSED as interval algorithm | Exact-rational feed-equivalent bounds, coproduct convention, incomplete/incompatible ledger rejection, synthetic tests PASS. Empty experimental file returns NO_MEASUREMENTS. |
| Actual isolated product yield and full-apparatus exergy | OPEN | No calibrated simultaneous material, product, optical/acoustic/magnetic input and exergy measurements. No empirical 100% claim. |

V5 is a cumulative manuscript; the old PDF and old ZIP are not included. All newly computed trajectories and rates are explicitly computational examples or fixed-connectivity diagnostics. No actual bench chemistry or independent DFT was performed. The stable-product target was chosen by the assistant using primary literature. The 627-state benchmark rates, geometry grid and time horizon were chosen for mathematical verification, not fit to experimental data. The full research goal remains NOT CLOSED.

# V6 extension — 2026-11-28 KST

Parent: extracted the full V5 ZIP, not the separately mounted subset. All 101 listed SHA-256 checks passed; transcript retained.

| Interface | Status | Evidence / limitation |
|---|---|---|
| Literature search and provenance | DATA ACQUIRED | 24 condition-tagged rows in `data/physical_sources_v6.csv`, with primary vs secondary vs correlation labels. Primary Fischer absolute magnetic curve and original 1994 rate table not retrieved. PDF screenshot calls for some mirrors failed; NIST table/fit screenshots succeeded. |
| Magnetic response | QUALITATIVE PRIMARY EVIDENCE | Fischer 1983: nonmonotone response in n-decane at 341.15 K, 0–0.9 T. Review half-field about 10 mT, high-field relative change about -17%; not the location of maximum or absolute yield. V5 monotonic control is synthetic only. |
| Oxygen inventory, photon and atom-economy bounds | CLOSED conditional | Exact fractions 9/71 nominal and 16/75 for reported rectangular inputs, target quantum-yield upper 4/25; no external oxygen, net CO, same photon normalization. Baseline only, not universal. Energy arithmetic floating point; no joint confidence level inferred. |
| Solvent kinetic input | PARTIAL DATA | Secondary room-temperature pivaloyl rates; acetonitrile reports 1.4e5 vs 1.9e5 s^-1, unresolved. Apparent Eyring inversion assumes 298.15 K and unit transmission; no calibrated n-decane cage rate. |
| Actual solvent properties | PARTIAL DATA | Klein et al. measured saturated viscosity and surface tension; 341.15 K correlation estimates, density interpolation and separate near-temperature atmospheric-pressure measurements. No calibrated mixture properties, vapor pressure, gas distribution or acoustic boundary. Antoine fits do not cover 341.15 K. |
| Linear acoustic transfer | CLOSED as small-signal model | Derivation about stable equilibrium of constant-property spherical bubble. Nonlinear real bubble chemistry OPEN. |
| Competing flux ratio theorem | CLOSED conditional | Exact upper and lower bounds from normalized ledger, sharp within abstract class. Physical inequalities not verified. |
| Mixed-control identifiability | CLOSED as counterexample theorem | Same single-control axes admit opposite interior responses. Actual joint response OPEN. |
| External solver | EXECUTED SUCCESS | Deepnote run 15f38cd6-10b8-49f6-94cf-14b6060589e8, six PBE0/def2-SVP fixed-UFF-geometry single points, all SCF converged. Exact source hash verified. Result summary transcribed from stdout; external output includes coordinates. No DFT minima, TS, excited surface, solvent, hyperfine or nonadiabatic rates. |
| Actual coupled reaction/transport residual | OPEN | No matched joint magnetoacoustic yield dataset located; unknown physical residual not bounded. |
| Physical 100% yield/selectivity/exergy | OPEN | Need calibrated full material, optical, acoustic and magnetic energy ledger. Target-only atom economy 60.5548% is not molar yield or exergy efficiency. |

All V5 benchmark numbers are retained as specified synthetic-model results, not physical estimates. V6 makes the independent fixed-geometry electronic calculation genuinely executed, but does not close the actual nonadiabatic reaction pathway. The actual control optimum remains unknown. Choices made by assistant: V5 target retained; PBE0/def2-SVP, UFF seeded geometry, source selection and conditional reported-box interpretation. No experimental observations produced in this session; no claim of 100% actual attainment.

# V7 extension — 2026-11-28 KST

Parent integrity: extracted the complete V6 ZIP. All 108 SHA-256 entries verified before modification (`results/v6_parent_manifest_check.log`). Separately mounted partial directory was not used as the authority.

| Interface | V7 status | Evidence / limitation |
|---|---|---|
| Actual competitive barrier | LITERATURE COMPUTATION | DMF 313.15 K pivaloyl CO-loss barrier 8.8 kcal/mol, Semeniuk et al. DOI 10.1002/ejoc.202501058. Different solvent and precursor; cannot be assigned to decane or treated as a measured rate. Eyring inversion uses unit transmission. Supporting file unavailable. |
| Excitation branching | CLOSED in stated inverse model | Yang et al. singlet/triplet fragmentation yield 0.31/0.40; feasible ISC 0.40–0.69 and conditional central-value rate interval. Primary text mirror checked; screenshot timed out. Not a confidence interval, microscopic SOC calculation or final-product yield. |
| Cage recapture and arbitrary-control yield | CLOSED theorem | Positive flux ledger, effective escape penalty, sharp constant-rate eventual yield; exact rational 1000 identities and 100x100 discrete updates. Flux hypotheses for actual reactor not established. |
| T3 pressure odds and Gaussian averaging | CLOSED within stated isothermal, noncavitating models | Exact pointwise envelope and Haar/Gaussian rate means. Real activation volumes, bubble/pressure histories, kinetic averaging error and joint response remain unknown. |
| Nonadiabatic norm transfer | CLOSED mathematical theorem | Unitary off-diagonal Duhamel leakage and existing open-system error transfer; real molecular coupling norms not known. |
| New external electronic calculation | SUBMITTED, NOT CERTIFIED | Deepnote PBE0/def2-SVP acyl geometry/rigid scan and ketone TDA jobs both running at final query, no retrieved completed outputs. No independent V7 transition state, excited surface or coupling claimed. V6 six converged single points remain valid for the stated model. |
| Pure-solvent thermodynamic input | PARTIAL | Sound-speed measurement campaign and reference EOS located. Raw table not retrieved. Third Deepnote CoolProp job rejected by parallel-run quota; no new EOS numerical output claimed. |
| Coupled physical chemistry/transport | OPEN | No matched calibration of magnetoacoustic field, mixture, bubble population, reaction fluxes or recovery. |
| Physical 100% goal | OPEN | Finite bounded-hazard model cannot reach exact unit conversion in finite time; ideal loss-free asymptotic class can. Statistical sample-size formula is iid Bernoulli only, not chemical-batch metrology. No physical measurements fabricated. |

Decisions made in V7: retain pivalaldehyde, use central photochemical values only for a stated no-return excitation model, use constant activation volumes for a conditional pressure theorem, choose density-fitted PBE0/def2-SVP and approximate room-temperature dielectric 1.99 for submitted scans, and TDA for spin-free vertical excitations. No choice was calibrated to a new laboratory dataset. Physical 100% attainment remains NOT CLOSED. The V7 authority is the cumulative PDF/LaTeX; prior source/results are retained, not prior PDFs/ZIPs.

# V8 extension — 2026-11-28 KST

Parent: full V7 ZIP extracted and all 117 manifest entries verified. The original V7 status and submission record describe their historical cutoff; V8 supersedes the running status of both electronic jobs. The authority is the single cumulative V8 PDF/LaTeX.

| Interface | V8 status | Evidence / exact limitation |
|---|---|---|
| Pivaloyl DFT geometry | EXECUTED SUCCESS | Deepnote run 21577f74-75b4-4877-b9b4-ed29de301660; density-fitted UKS PBE0/def2-SVP. SCF and geometry converged; RMS gradient 3.49795e-5 Hartree/bohr, C--C 1.5361371 A, S2 0.752907653. No Hessian index or minimum certificate. |
| Rigid separation energy curve | EXECUTED SUCCESS (specified electronic model) | 7 gas + 7 ddCOSMO eps=1.99 SCF points. Relative sampled maxima 108.9623 / 111.2653 kJ/mol. Fixed remainder geometry, nominal dielectric, no continuous path or stationary TS certificate, no activation free energy. |
| Ketone vertical excited states | EXECUTED SUCCESS | Deepnote run 1d7be147-bf26-4c74-b29f-8f429539008e. Three singlet and three triplet TDA roots converged at fixed UFF geometry; lowest vertical gap 0.662994886 eV. 313-nm photon differs from calculated first singlet by 0.218289579 eV. No SOC/derivative coupling or independent ISC rate. |
| Actual pure-solvent vapor pressure | DATA + CONDITIONAL BOUND | Morgan & Kobayashi (1994), Tables 2/4 screenshots verified; Wagner fit at 341.15 K = 2.292224218 kPa; conditional monotonic bracket 1.5019365--4.060875 kPa using reported instrumental limits and positive Clapeyron slope. Fit residual 0.14% not maximum error. No mixture or cavitation threshold. |
| Acoustic physical inputs | DATA + POSTPROCESSING | 2024 primary article pure decane endpoints at 333.15 K and nominal 0.1 MPa: rho=699.31 kg/m3, c=1099.6 m/s; K_s and impedance computed. No extrapolation to 341.15 K. Article tables retrieved as text; separate SI PDF unavailable. |
| Robust rate-box yield | CLOSED theorem in defined cage model | Exact sharp limiting interval for arbitrary bounded time/feedback variations with d_->0, ell_->0; finite-time residual bound and sufficient target-tolerance criterion. Independent box endpoints attainable by constant corner rates. 32 exact corners and 4096 rational discrete updates checked. Illustrative rates not measured. |
| Microscopic versus kinetic joint effects | CLOSED conditional theorem | Integral mixed-response bound, additive-generator counterexamples of both signs with rational exponential enclosures. Actual response derivatives unknown. |
| Survival-weighted model error and optimization | CLOSED conditional theorem | Signed-mass Duhamel bound weights transient row errors by actual population; model-to-physical optimum loss <=2epsilon+zeta. Requires common absorbing rows and uniform physical residual bound. |
| New EOS/TS/SOC work | OPEN | Pure-decane EOS job twice refused by parallel quota in V8; NIST state-point query inaccessible. No unrelated project stopped. No independent solution TS, IRC, Hessian, SOC, basis/functional error, or mixture EOS certified. |
| Real coupled chemistry, reactor and energy efficiency | OPEN | No matched magnetoacoustic response, activation volumes, cavitation field or material/exergy measurements. No new bench experiment. Exact unit physical yield, selectivity and efficiency not established. |

Choices made without additional user specification: retain pivalaldehyde and its prior molecular model; use the existing V7 gas/nominal-dielectric rigid scan and fixed-geometry TDA; choose Morgan--Kobayashi primary fit and separate 333.15 K acoustic data without extrapolation; choose a synthetic independent rate box to test the new inequalities. The selected numeric records are transcribed from Deepnote snapshots rather than a raw full-output export. The two original source hashes are independently verified. Arithmetic postprocessing is local and does not constitute external quantum-chemistry execution. The new numerical and theoretical claims have explicitly different evidence categories. Overall physical target NOT CLOSED.

# V9 extension — 2026-11-30 KST

Parent authority: the entire V8 ZIP was extracted and all 124 manifest entries passed (`results/v8_parent_manifest_check.log`). Prior source, data, numerical evidence and historical status retained. New authority: the V9 cumulative manuscript. No previous PDF/ZIP included.

| Interface | V9 status | Evidence / exact limitation |
|---|---|---|
| GitHub specialist solver | EXECUTED SUCCESS | Public standard `ubuntu-latest` runner, PR #26, commit cb84aceee889d6f6142a7168728166195cd9daef; run 46361071641, job 141656119845. PySCF 2.15.1, PBE0/def2-SVP, textbook water and OH Cartesian Hessians. Maximum symmetry residual 1.607674e-10 Hartree/bohr^2. Fixed nonstationary geometries; this is not a target-specific Hessian or stationary-point certificate. |
| Pure n-decane EOS | EXECUTED SUCCESS | GitHub run 46361439229 job 141657264941, commit 165e97181465899450bbb42b678ea6ba05f46188; CoolProp 8.1.0 HEOS. Three temperatures, pressure 101325 Pa, saturation properties separately evaluated. At 341.15 K rho=692.975639 kg/m^3, sound speed=1069.514773 m/s, vapor pressure=2.298946 kPa. Comparison with independent V8 sources is a diagnostic, not a rigorous EOS error or mixture calibration. |
| Exact finite-horizon optimization | CLOSED theorem | Attainable lower and upper constant rate corners for all finite times in independent rectangular box; verified by a backward value-function comparison, 1600 exact rational regression updates, and exact rational uniformization enclosures. Physical admissible controls may be correlated; their attainable endpoints are not known. |
| 3D microscopic recapture | CLOSED theorem in shell model | Exact spherical killed diffusion committor with radiation boundary and escape. Six local floating-point boundary-value crosschecks, max difference 4.1431e-13. Contact radius, diffusion coefficient, intrinsic reactivity and cage geometry are not measured for actual molecules. |
| Equilibrium spin-energy bound | CLOSED theorem in specified model | Equal isotropic g for two spins in each equilibrium manifold and fixed Eyring prefactor imply rate factor <=1.007122 at 0.9 T and 341.15 K. Not a bound on nonequilibrium radical-pair selectivity or orbital/other field couplings. |
| Optical recirculation lemma | CLOSED theorem in stated ledger | Identical independent intact-feed returns do not eliminate competing absorption; aggregate absorbed photons per target =1/p_Y. Historical hexane central-value ceiling 9/71 under no repair; not a prediction for new joint controls. |
| Reaction-specific electronic closure | OPEN | Prior V8 gas geometry/rigid scans and TDA are retained. New private Hessian diagnostic source syntax checked only, not executed. No pivaloyl minimum/saddle Hessian, IRC, SOC, derivative coupling, converged solution reaction path or independent rate calculation. Private free allowance could not be verified; no private runner or private data upload initiated. |
| Actual cavitation and coupled selectivity | OPEN | Primary organic-solvent sonochemistry study and current methodological primer located; no matched target-mixture magnetic/acoustic yield, pressure distribution, solvent decomposition rates or energy data. |
| Physical 100% | NOT CLOSED | No new experiment; actual chemistry, separation, recycling, device exergy and material ledger remain unverified. |

Choices: retained V8 pivalaldehyde target, used illustrative rate boxes and shell for constructive mathematical verification, selected textbook molecules and public pure-fluid reference points for safe standard-runner validation; added public workflow on main and PR-triggered extension on branch. PR #26 left unmerged. No unpublished manuscript, original target data or proofs uploaded publicly. No paid runner selected. Selected GitHub stdout was transcribed; the final workflow file Git blob SHA was independently matched to the remote object. No full raw log export is included. The EOS pure-fluid calculation closes the earlier blocked solver task, not the actual mixture constitutive error. All internal theoretical checks use local computation and are distinguished from externally executed solver work.

# V10 extension — 2026-12-01 KST

Parent V9 full archive extracted and all 137 SHA-256 entries passed (`results/v9_parent_manifest_check.log`). Previous PDF replaced by one cumulative source/PDF; historical evidence retained.

| Interface | V10 status | Evidence / exact limitation |
|---|---|---|
| Five-state product-protected recovery and finite horizon | CLOSED theorem in specified CTMC | Sharp independent rate-box corners including vulnerable product P and recovery R, history-dependent controls, exact limiting product formula; 2048 exact rational comparisons, 10 rational enclosures, max internal width <7.47e-49, independent floating comparison <2.23e-16. Example rates synthetic. |
| Product destruction and dose budget | DATA + CLOSED hazard theorem | Two NIST gas-phase OH/pivalaldehyde rate records, exact prescribed-hazard survival ledger and exposure criterion; no liquid-phase destruction rate, actual OH exposure or separation data. |
| Reflected-shell diffusion and spin leakage | CLOSED theorem in stated model | Exact reflecting-shell capture committor, mean contact time, second-moment bound and spin-dependent pathwise leakage bound with spin-independent stopping and unitary dynamics; six local BVP checks, max discrepancy <1.70e-13. Real cage geometry, diffusion, spin couplings and radiation rates unmeasured. |
| Pure-fluid bubble fold | CLOSED algebra within static isothermal bubble model | V9 externally computed pure-decane EOS; assumed 5 um radius and fixed gas, static fold and small signal calculations only; not actual cavitation inception or safe operating settings. |
| Public stationary saddle pipeline | EXECUTED SUCCESS | GitHub Actions run 46531240216 job 142245397809 commit 3cf5d901ffb38e7760ca22c0d8777091bf5c32b0. H3 UHF/STO-3G stationary diagnostic: gradient max 3.636e-14 Ha/bohr, projected eigenvalues one negative three positive, both +/- displacements downhill. No complete IRC, interval certificate, or target molecule result. Public PR #26 left open/unmerged. |
| Local stationary point and inertia certificate | CLOSED mathematical criterion | Contraction mapping and Weyl index tests given certified ball bounds; such bounds have not been established for actual target. |
| Actual molecule Hessian/TS/IRC and SOC | OPEN | Independent private free-run allowance not verified; no actual-target solver job initiated. Published DMF barrier reconfirmed but supplement retrieval HTTP 403. Prior V8 electronic calculations retained. |
| Actual magnetoacoustic cavitation, chemical coupling, recovery and exergy | OPEN | No matched physical inputs or experiment; synthetic rates and assumed bubble are not measured. Overall physical 100% remains NOT CLOSED. |

Choices: retained pivalaldehyde; included product destruction and protection as separate states; used synthetic independent rate box, spherical reflecting relative-coordinate shell with spin-independent contact, fixed-gas isothermal bubble, gas-phase kinetic data only in gas-phase model, and public textbook H3 as generic solver diagnostic. Public workflow updated on prior PR branch; no unpublished target data or proof posted publicly, no paid runner selected. GitHub output is selected stdout transcription, not full raw export. User's target 100% remains unchanged; no actual target-specific transition state or experimental efficiency claimed.

# V11 extension — 2026-12-02 KST

Parent V10 full archive extracted; all 144 SHA-256 entries matched (results/v10_parent_manifest_check.log). Prior code, results, figures, physical-data sources and historical ledgers retained. Manuscript updated as one cumulative document.

| Interface | V11 status | Evidence / exact limitation |
|---|---|---|
| Noncommuting spin-selective contact and radial diffusion | CLOSED theorem in stationary shell model | Exact operator Robin boundary inverse, energy uniqueness and positive stochastic local-time representation; constant H,K,D and reflecting shell. 12 synthetic combinations, 36 FD cross-checks; max residual 8.88e-16, max 400-interval discrepancy 1.7791e-6. Floating-point diagnostics, not interval arithmetic. |
| Target-only absorption and dark space | CLOSED theorem in stated model | Largest H-invariant subspace in ker K is intersection ker(K H^j); exact eventual yield 1-Tr(P_dark rho); no bulk loss and Kd=K. Three synthetic bright cases reproduce I within 4.48e-16. Actual chemical reactivities not measured. |
| Operator PDE residual transfer | CLOSED theorem | Stochastic norm bound for uniform bulk and inner residuals, exact outer boundary, K>=kappa I and lambda>0. No actual molecular residual bounds supplied. |
| Nonlinear acoustic confinement | CLOSED theorem in fixed-gas isothermal RP model | Pressure-square energy estimate and first-exit proof. Uses previously executed pure-decane EOS at 341.15 K; example initial radius and interval, not measured cavitation threshold. |
| Positive viscous loss for a nontrivial finite-time cycle | CLOSED theorem in specified RP model | Total-variation and Cauchy--Schwarz bound. Example cycle loss >=4.9945994e-16 J; not whole-device efficiency or universal gap. |
| Physical literature | RECONFIRMED primary abstracts | Fischer 1983 DOI 10.1016/0009-2614(83)87287-X, Tsentalovich/Fischer 1994 DOI 10.1039/P29940000729. No new complete tables or matched magnetic/acoustic data. |
| Actual molecular Hessian, TS, IRC and SOC | OPEN | GitHub Dr private repository access confirmed (push permission); free minute allowance/billing balance not available through the connector. No new target specialist run or public data disclosure. V6--V10 executed solver records retained; private_hessian_v9.py remains unexecuted. |
| Actual reactive cavitation and final yield/exergy | OPEN | No matched physical H(r,B), spin-selective contact rates, mixture EOS, gas transfer, cavitation field, reaction hazards or calorimetry. Exact physical 100% remains NOT CLOSED. |

Choices made: retained pivalaldehyde target, selected stationary spherical shell with scalar diffusion, constant H/K and local-time contact absorption; used nondimensional two-level parameters for algorithm checks, not molecular measurements. Used V9 pure-fluid properties and assumed single-bubble geometry and time for numerical illustration. New external specialist solver execution not performed; no Deepnote use, no paid resource, no unpublished data uploaded. No claim of a comprehensive independent revalidation of all earlier mathematical claims: parent archive integrity and new derivations/tests were checked.

# V12 extension — 2026-12-03 KST

Parent V11 full archive extracted. All 152 SHA-256 entries matched (`results/v11_parent_manifest_check.log`). Previous code, evidence and figures retained; the cumulative manuscript PDF and LaTeX are updated rather than including historical PDFs or ZIPs.

| Interface | V12 status | Evidence / precise limitation |
|---|---|---|
| Actual tert-butyl proton hyperfine input | PRIMARY DATA | Fessenden and Schuler 1963 DOI 10.1063/1.1701415, rotationally averaged 22.72 G in liquid hydrocarbons; no uncertainty or matched pivaloyl/decane tensor recovered. Vollenweider/Fischer 1986 CIDNP primary abstract reconfirmed. |
| Exact nine-proton one-sided benchmark | CLOSED theorem in specified model | 2048 spin dimensions, five irreducible total-J sectors; exact rational yield and short-time M2=27 A^2/16. Seven independent spectral checks, maximum floating discrepancy 3.33e-16. Model excludes pivaloyl couplings and real reaction rates. |
| Balanced spin-contact minimax control | CLOSED theorem in specified instrument | Determinant upper bound, balanced permutation construction for m=n, sharp two-contact formula. Five rational determinant/trace tests. Ideal p=3/4 example reaches 99.99990463 percent after ten periods; assumed controllability and contact probability, not actual chemical achievement. |
| Noncommuting protected recovery | CLOSED theorem | Uniform effect inequalities valid across feedback histories and classical direct-sum compartments. Example exact dual recurrence passes all 20 tests. Model worst limiting yield 99.65382532%, guaranteed lower 99.63391050%; synthetic survival and recovery inputs. |
| Operational effect reconstruction | CLOSED theorem and synthetic arithmetic | 2n^2-n preparation settings, explicit operator-norm error, eigenvalue acceptance tests. Two-level six-setting error box: 64/64 rational vertex tests; no physical state preparation or ppm measurement claimed. |
| Functional reactor/controller blueprint | CONCEPTUAL | Vector architecture, separate material and power ledger, product protection and independent safety inhibit; no hardware, dimensions, verified circuit, hazard qualification or fabrication specification. |
| Actual Hessian, TS, IRC and SOC | OPEN | DMF literature barrier reconfirmed, supplement access unsuccessful; private Dr access/push confirmed; no billing or free-minute tool. Manual-only private endpoint workflow included but neither uploaded nor dispatched. No new specialist result, no public target data upload, no paid computation, no Deepnote use. |
| Actual mixture cavitation and chemical coupling | OPEN | Prior pure-fluid EOS and acoustic bounds retained, no actual mixture EOS, joint response, pressure/temperature histories or state-resolved physical reaction effects measured. |
| Actual isolated yield/selectivity/exergy | NOT CLOSED | New mathematical conditions do not certify physical attainability. No new experimental observations. |

Choices made: one-sided zero-field nine-equivalent-proton Hamiltonian, rounded free-electron gyromagnetic convention, equal singlet/triplet rates, unconstrained inter-contact unitary permutations, synthetic p=3/4 and illustrative b=eta=999/1000, synthetic metrology effects and functional safety architecture. These are explicitly model/engineering choices, not fitted laboratory parameters. All V12 numerical work is internal arithmetic and linear algebra. Parent integrity is not a comprehensive independent re-proof of V1--V11. New sections and the modified figure were compiled and rendered. Overall physical goal remains NOT CLOSED.

# V13 extension — 2026-12-03 KST

V12 cumulative parent archive: all 164 hashes verified (`results/v12_parent_manifest_check.log`). New dimensioned reference model, figures, code and computed results retained. No old ZIP/PDF stored in the new archive except the prior figure PDFs and historical solver evidence. Main paper is updated and cumulative.

| Interface | Status | Evidence / limitation |
|---|---|---|
| Geometry and architecture | REFERENCE DESIGN | Three-sheet A4 vector plan/section, process/instrument architecture, electrical equivalent. Nominal wall only; material, joining, pressure rating, transducer and separator selection not qualified. NOT FOR FABRICATION OR OPERATION. |
| Hydraulic computation | EXECUTED | Four curved toroidal Stokes cross-section grids, 51,429 unknowns max; pressure-equivalent 7.85744149 Pa, discrete residual 1.652e-11; straight analytic profile check. No finite-Re secondary flow, fittings, full CFD or actual mixture. |
| Coil computation | EXECUTED | 200-filament Biot–Savart, independent angle quadrature; 0.869197392 mT/A ring center, sampled range 0.865074–0.872909 mT/A, approximate R/L, lumped thermal; no continuous interval field/inductance error, coil lead, finite conductor or actual driver. |
| Periodic acoustic computation | EXECUTED | Three wrapped Gaussian sources, 256/1024 phase combinations, 1024/2048 Fourier grids, relative PDE residual <=8.02e-14, power ledger; phenomenological damping and specified pressure, no electromechanical or wall-coupled full-wave calibration. |
| Isolated bubble computation | EXECUTED | Three nonlinear RP integrations, 20 cycles, 20 kHz and small-signal resonance, normalized energy residual <=2.362e-13. Fixed gas/isothermal single bubble, no cavitation population/chemical model. |
| Optical/spin/transport/thermal | EXECUTED | 64/128/256-cell positive SSPRK2, 13 sensitivity/control cases, step halving, 4096 independent characteristic parcels, 16/32-point quadrature. 256-cell recovery 37.719897%, characteristic 37.735109%; all coefficients synthetic except EOS and one-sided ESR. Mass residual <=1.72e-15, photon residual <=3.39e-21 mol, heat residual <=2.26e-14 J. No atom-resolved byproduct identity or whole-device heat/energy model. |
| Reference control comparison | EXECUTED + PROVED BOUNDS | 1001 centerline DC currents with Lipschitz interpolation allowance; pressure-only branch gain <=3.108e-14 under assumed averaged-rate law. Zero-current sample best; matched no-field case 38.484198%, both fields 37.669767%. This is not continuous interval SCF or a physical optimum. Synthetic 0.7 capture factor precludes unit yield in this reference class. |
| Fault injection and independent timing contract | EXECUTED + MODEL THEOREM | Five RL/thermal control cases, one refined fault run. Original sampled controller does not imply 2 A worst-case ceiling (bound 2.777143 A). Revised independent threshold/measurement/inductance/latency contract gives 1.9885714 A for 40 us; 48 exact-ZOH corner combinations checked. Physical hardware independent latency, safety and discharge path not measured. |
| Actual molecular Hessian/TS/IRC/SOC and reaction-specific 3D coupling | OPEN | Existing historical results retained. Dr private visibility and push verified. Connector exposes no remaining included usage/budget; new target-specific specialist jobs not executed, no public disclosure, no paid resource, no Deepnote. Full Navier–Stokes, wall vibration, reactive cavitation, and matched kinetics not executed. |
| Physical design release / exact 100% yield, selectivity, exergy | NOT CLOSED | No actual calibrated mixture, pressure-rated components, physical circuit, separator, product metrology, hazards qualification or full utility power. Reference 341.15 K is above reported decane flash point. No actual hardware built or operated. |

Choices made without additional specification: retained pivalaldehyde target; selected small toroidal geometry, pure-decane property state, filament pair, three Gaussian sources with specified low pressure and phenomenological damping, a fixed-gas bubble and synthetic optical/kinetic/recovery coefficients, centerline spin model and ideal thermal/driver/protection assumptions. Chosen design is intended for computational verification, not actual operating recommendations. No-field improvement is accepted rather than tuning parameters to manufacture positive synergy. The timing contract is derived after identifying the original sampling flaw. During development the independent characteristic script initially had integer-array dtype errors; the code was corrected to floating arrays, balance assertion added and the final successful results replace the failed draft outputs. Plot y-axis was corrected after visual inspection. Numerical residuals and refinements are not directed-rounding continuum certificates. Parent hash integrity does not re-prove every historical result.

# V14 extension — 2026-12-12 KST

V13 archive all 186 SHA-256 entries matched (`results/v13_parent_manifest_check.log`). Historical results and figure PDFs are preserved; current manuscript and source replace the previous main document. No old ZIP included.

| Interface | V14 status | Evidence and limits |
|---|---|---|
| One-sided nine-proton static spin optimum | CLOSED (specified model) | Exact rational determinant/minor Laplace expression; integer P,Q degrees 120,120 in b², derivative numerator degree 238; 121/121 positive denominator, 239/239 negative derivative Bernstein coefficients on [0,9/25]. Unique maximum b=0, 17623/28288. 61 independent stored V13 spectral comparisons, max 4.44e-16. Common equal rate k/abs(A)=1, initial singlet, no second-radical interactions or microscopic dynamic pulses. |
| Continuum reference recovery optimum | CLOSED numerical enclosure (specified model) | 8192 phase midpoints, eight time panels, directed Decimal precision 40, exact rational event times; analytical phase and time quadrature bounds. Quasi-static control optimum within [0.38535685653410025, 0.38566284824269382], including bounded averaged-pressure response. Stored decimal inputs treated as exact; no physical uncertainty, diffusion or cavitation. Coarse run retained. |
| Fixed reference yield ceiling | CLOSED (specified model) | Uniform-phase Jensen conversion upper ~0.90620805749; fixed branch factor 0.7*17623/28288; all-time static/no-sound yield <=0.436089507919. Even perfect recovery cannot remove these losses. Not a universal physical no-go. |
| Reaction-rate requirements | CLOSED (zero-field spin model) | Four exact rational threshold brackets. No assumption that rates are chemically realizable. |
| Physical evidence and design review | PARTIAL | Primary Fischer and Tsentalovich abstracts reconfirmed; matched pivaloyl tensor, reaction parameters and joint field response not recovered. Updated functional review sheet; V13 dimensioned reference geometry retained, no new fabrication or operating release. |
| Actual TS, IRC, Hessian, SOC, full reactive 3D simulation | OPEN | Private Dr access confirmed; included usage or zero-overage budget not verifiable. No new specialist job launched. Updated manual workflow copy requests 400-day retention; no account or repository setting changed. |
| Physical isolated yield/selectivity/exergy | NOT CLOSED | No actual reaction or hardware observations. Physical 100% not established. |

Choices: retained fixed V13 geometry and decimal input convention; restricted new optimum to quasi-static branch choice, common fixed rate with bounded acoustic perturbation and zero-diffusion characteristic transport. Decided against claiming field-on benefit in this reference class. The initial symbolic global rational cancellation attempt timed out; sequential polynomial products completed. V14 used local exact arithmetic, no Deepnote or paid computation, no unpublished public disclosure. Previous GitHub logs are historical selected outputs, not reconstructed full raw exports. No new physical data or whole-apparatus validation is inferred from this certificate.

# V15 extension — 2026-12-14 KST

V14 parent archive: 205/205 SHA-256 entries matched, ZIP CRC passed. See `results/v14_parent_manifest_check.log`. Current paper and manuscript source supersede the parent; all prior numerical data and solver evidence are retained. The parent integrity check is not an independent re-proof of all historical mathematics.

| Interface | V15 status | Evidence / limitation |
|---|---|---|
| Physical precursor evidence | PARTIAL | Moniz et al. (1975) support a triplet precursor to pivalaldehyde in carbon tetrachloride. Primary text mirror excerpt was available; page-image retrieval failed. Fischer's n-decane field-response abstract is consistent qualitatively with a triplet-preparation response. The actual n-decane spin density, polarization, and preparation fraction remain unknown. |
| Full static field-axis extrema | CLOSED in inherited model | Exact integer derivative coefficients: 68 negative, 171 positive, one sign change; 121 positive denominator coefficients. Unique positive minimum of singlet branch, certified root bracket and exact rational evaluation; complementary mixed-triplet branch maximum at approximately 2.889812 mT on the rounded ESR scale. Equal spin-independent decay, one-sided nine-equivalent-proton Hamiltonian only. |
| Preparation-aware transport | CLOSED model audit | Frozen inherited no-sound transport factor, triplet-initial scalar branch and 600 s recovery ~8.75669--8.76365%. No new CFD or physical yield claim. Full-axis field maximum is outside the original V13 certified coil range. |
| Constructive dark-space removal | CLOSED in ideal gated-contact class | Twelve proper collective rotations, free hyperfine drift, one bare plus twelve conjugated target-only contacts. Exact projector sum >=3/4 I, per-cycle analytical capture >=9/484, 737 cycles sufficient for residual <=1e-6. All five nuclear-spin sectors, maximum twirl residual 1.447e-14, ledger residual 1.111e-15. Ideal lossless controls and contact gating not established for real chemistry. |
| Triplet-origin mixing-speed and competing loss ceiling | CLOSED as theorem | Uniform off-diagonal Hamiltonian bound and positive spin-independent competing loss imply strict subunit yield ceiling for every permitted waveform; 16 independent two-level ODE diagnostics, max ledger error 3.991e-11. Pathwise extension requires exogenous spatial motion and uniform bounds; no general spin-changing dissipator. |
| Target-only atom economy and device exergy | CLOSED identity / strict inequality under specified device assumptions | NIST rounded neutral masses give exact decimal ratio 861323/1422386 = 60.55480017%; not a molar-yield ceiling. Positive viscous entropy production in a nonzero no-slip Newtonian flow precludes exact unit finite exergy efficiency for that dissipative device with complete accounting. No matched neutral reaction free energy or whole-device numerical exergy. |
| Transition state, IRC, molecular SOC | OPEN | Independent literature DMF barrier and method checked; coordinate supplement not recovered. No new molecule-specific specialist job executed. No inferred n-decane kinetic constants. |
| Reactive 3D cavitation, hardware, and physical synthesis | OPEN | V13 drawings retained as computational reference, new preparation-aware validation architecture supplied. No new three-dimensional reactive multiphysics simulation, physical pulse system, materials release, or physical observation. |
| Physical 100% target yield/selectivity/exergy | NOT CLOSED | Exact ideal capture is not exact recovered chemical yield. Matched initial spin density, channel rates, losses, calibrated acoustic/transport and complete exergy evidence remain required. |

Decisions and limitations: retained target and earlier model parameters; extended the static field domain as a mathematical audit, not a design operating range; selected an ideal collective rotation and gated contact construction, not an asserted hardware pulse implementation; used exact rational/integer arithmetic and local Python numerical diagnostics. GitHub Dr private visibility and push permission confirmed but the connector exposes no verified included-usage balance or zero-overage spending limit. No new specialist workflow launched, no paid resource, no Deepnote, no unpublished public disclosure or repository-wide settings change. Existing manual private workflow and historical solver records retained; no new full raw historical solver logs recovered. Neutral aldehyde formation enthalpy and matched solution free energy not recovered. No fabricated physical measurement or claim of actual device closure.
