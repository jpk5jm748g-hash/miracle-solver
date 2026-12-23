# GHD R10 — authoritative verification ledger
Date: 2026-12-14 KST
Original finite-c microscopic quantum-to-ordinary-fluid target: **NOT CLOSED**.

## New analytical results (within precisely stated scopes)
- Section 61: full measurable Pauli-blocking rigidity for the actual hard-core Gaussian full-line Born collision kernel. Unbounded essential support excluded by an arcsine shell estimate; bounded support with an open gap excluded by an explicit elastic triple; full essential interval with measurable holes excluded by a density-point construction and a nondegenerate partner chart. All stationary physical finite-energy states are vacuum, a filled interval, or a drifting positive-temperature Fermi distribution. Every nonstationary datum enters the strictly interior Pauli box almost everywhere at all positive times. The proofs use named R05/R07/R09 analytic results. This completes stationary classification, not general temporal convergence.
- Section 62: actual finite-c and hard-core Gaussian three-body interaction is an exact norm-convergent density-mode sum, with M"obius label-coincidence subtraction, explicit Gaussian Fourier-tail norm error and intermediate finite-energy Bethe spectral cutoff error. Valid at each fixed finite N,L; not a uniform thermodynamic many-pair form-factor estimate.
- Section 63: necessary-and-sufficient matrix spectral target law for convergence of compressed unitary propagators to an accretive charge semigroup. Explicit continuous density on the dissipative subspace and conservative atoms on its orthogonal complement. Vanishing maximal atomic mass and divergent absolute moments on directions with positive dissipation. Actual perturbed measure convergence remains open.
- Section 64: norm bounds on microscopic free hard-core density commutators, quantitative comparison of actual positive sequential Gaussian characteristic law with ordered quantum expectations, and continuous-path weak convergence for the R05 prepared unperturbed continuum quasifree state with an increasing observation grid. Uniform increments, finite-dimensional convergence, and tightness proved; mean total physical energy injection O(epsilon^(13/12)) with m=ceil(epsilon^(-1/4)), delta=epsilon^(1/3). Not a perturbed or finite-c path limit.
- Section 65: exact Rankine--Hugoniot compression law for the ordinary equilibrium Euler closure, strict entropy increase for compressive shocks and decrease for rarefactive jumps; distributional admissibility of a strong local-equilibrium kinetic limit. Does not establish existence of this limit or uniqueness of shocks for arbitrary data.

## Reproduction and verification
- R09 external SHA-256 and every internal manifest member verified before extension. All historical source proof sections, code, figures, datasets and logs preserved. Top-level manuscript, README, STATUS and manifest updated; prior results used as named dependencies, not exhaustively independently reproved, and previous scripts not all rerun.
- New `code/verify_r10.py`: PASS. 12,000 dense-hole chart configurations, six scales; largest momentum and energy residuals 2.22e-16 and 1.33e-15. Four open-gap examples. Scaled chart expansion error 0.08040 -> 0.004147.
- Actual finite-volume interacting N=3, c=1, L=2pi, sigma=.6 resonant Bethe pair: direct quadrature |V_BA|=.1457105971363; Fourier index K=10 gives difference 6.27e-13, exact-arithmetic Fourier-tail bound numerically evaluated as 1.184e-8; maximum density-mode inclusion-exclusion residual 1.78e-15. The intermediate energy-cutoff estimate is analytic, not an exhaustive eigenbasis simulation. New values are not interval certificates.
- Cyclic free regulator dimensions 32,64,128,256: one-particle commutator and exact quasifree determinant checks (Gaussian integration) for two sequential observations. Characteristic error .0779193 -> .0201743; each below the analytic comparison bound. Increment moment check passes. This is not a numerical simulation of the continuum path theorem or an interacting-path simulation.
- Equilibrium shock checks: compression ratios 1.001..1.95; maximum flux residual 5.68e-14. No shock-capturing PDE simulation. Parameters selected for reproducibility, not calibrated measurements.
- 110-page A4 cumulative English PDF, 24 figures, 24 tables, 32 references. Two-pass LaTeX with no overfull or undefined warnings in final pass. All 110 pages rasterized, 0 out-of-page text blocks, title and new pages inspected. Historical member identity audit, ZIP and SHA-256 verification recorded at packaging.
- Local Python/NumPy/SciPy and LaTeX; no external specialized solver or formal proof assistant required for the newly executed diagnostics. No GitHub job, Deepnote, paid resources, empirical fit or scientific priority claim. Earlier interval certificates preserved unchanged. The published Le et al. Nature 618 (2023) abstract and data availability were checked; DOI dataset and source-data lookup inaccessible. No data fit performed.

## Remaining original obligations
1. Finite-c dynamical local GGE and microscopic current convergence; thermodynamic finite-density many-pair operator form factors.
2. Actual perturbed volume-uniform scaled Kubo--Mori resolvent / spectral convergence including higher-order memory and resonance control; derive the actual nonlinear quantum collision law, not only its Born candidate.
3. Full-line nonlinear Born strong cluster existence and energy tightness for arbitrary nonstationary data; individual convergence, nonlinear kinetic and microscopic Euler/Navier--Stokes limits including shocks.
4. Perturbed finite-c sequential measurement and fluctuation path limits (R10 solves the prepared unperturbed hard-core endpoint only).
5. Calibrated experimental comparison with the actual perturbation and measurement uncertainties.

Natural-principle theory: no device blueprint required. The complete original target remains NOT CLOSED.

---
## Historical ledgers (preserved verbatim)
# GHD R09 — authoritative verification ledger
Date: 2026-12-13 KST
Original finite-c microscopic quantum-to-ordinary-fluid target: **NOT CLOSED**.

## New analytic results (under the exact stated scopes)
- Section 56: actual hard-core Gaussian full-line Born shell chart using two measurable partially occupied partner sets. No smoothness of occupancy or positive pointwise kernel lower bound required. Every positive-entropy zero-production state is a Fermi distribution; local boundedness of log odds follows rather than being assumed. Finite union indicator states: zero production iff a single filled interval; multiple components acquire positive entropy immediately. Arbitrary measurable pure-state supports are not classified. Positive entropy data become strictly interior almost everywhere at every positive time, without a uniform log-odds bound.
- Section 57: physical entropy continuous in L1 on bounded energy sets; every strong L1 cluster point of a positive-entropy homogeneous trajectory is thermal, with same mass, momentum, limiting entropy, and possibly deficient energy. All such points are identical. For a matching thermal reference, entropy convergence, weighted L1 convergence, and existence of one energy-preserving strong L1 cluster are equivalent. Compactness and energy tightness for general data are NOT established. Smooth positive-temperature spatial Fermi profiles that are exact periodic kinetic solutions must be spatially constant and stationary.
- Section 58: actual continuum finite-volume Hamiltonian, finite isolated eigenspace, bounded perturbation: explicit second-order unitary approximation uniformly up to T/lambda^2; rotating frame unitary averaged second order. Constants depend on finite-volume spectral gap and operator norm. No volume-uniform estimate or dissipative quantum kinetic limit follows.
- Section 59: exact Gaussian sequential measurement instrument, characteristic map and energy injection identity at finite c and hard core; vanishing mean energy injection and readout variance for fixed finite number of observations with delta=epsilon^alpha, 0<alpha<1. Does not prove convergence of measured correlations or paths.
- R08 uniform-time counterexample retained. No arbitrary full microscopic thermalization claim.

## Reproduction and verification
- R08 external SHA-256 and all entries of its internal manifest checked. Historical source proof sections, code, figures, datasets and logs preserved. Top-level manuscript, README, STATUS and manifest updated. Earlier proofs used as named dependencies, not independently exhaustively reproved; earlier scripts not all rerun.
- `code/verify_r09.py`: PASS; local Python/NumPy/SciPy, no external solver, GitHub or Deepnote. 10,000 collision-chart samples: momentum and energy residuals 1.77636e-15 and 2.84217e-14; Jacobian range 0.97807577 to 1.02324261. Two-interval blocking counterexample amplitude 3.41769479. 41-state hard-core N=3 P=0 truncated momentum matrix, modes -9..9, L=2pi, sigma=.8; E=14 cluster of rank 2, projected gap 4, scaled time 121.73902097. At lambda=.025 first/second/rotating-frame errors .9576984363/.0019330180/.0013138388. Single-particle Gaussian measurement phase-kick energy identity residual <=2.665e-15; independent 3-level instrument quadrature residual 4.476e-16. All numerical results ordinary floating point, not interval certificates, full continuum simulation, or measurements. Parameters chosen as reproducible dimensionless benchmarks.
- 98-page A4 manuscript, 21 figures, 21 tables, 32 references; two-pass LaTeX, no overfull/undefined warnings detected. All pages rasterized and text bounds checked; first and new pages visually inspected. Hash and ZIP verification at final packaging. No calibrated experiment comparison; earlier repository access failure remains in historical ledger.

## Remaining original obligations
1. Finite-c dynamical local GGE/current convergence, including actual finite-density many-pair form factors.
2. Thermodynamic and weak-coupling uniform perturbed Kubo--Mori resolvent/higher-order control and identification of the actual quantum collision law.
3. Arbitrary measurable pure-state blocked equilibria, strong cluster existence and energy tightness in full-line nonlinear Born dynamics; nonlinear kinetic and microscopic Euler/NS limits including admissible shock selection.
4. Perturbed finite-c sequential measurement and path/fluctuation limits, beyond energy backaction estimates.
5. Calibrated experimental comparison with actual perturbations and uncertainties.

Natural-principle theory, no hardware blueprint required. No claim of full closure or priority.

---
## Historical ledgers (preserved verbatim)
# GHD R08 — authoritative verification ledger
Date: 2026-12-04 KST
Original finite-c microscopic quantum-to-ordinary-fluid target: **NOT CLOSED**.

## R08 proved statements (at the precise scope in sections 51–55)
- Nonlinear full-line hard-core Gaussian Born loss upper bound C(M,E,sigma)/(1+|p|) for every Pauli-bounded finite-energy homogeneous solution, and pointwise survival lower bound. No thermal lower bound, small perturbation or log-odds-band assumption.
- Exact fixed-M,P,E compactly supported packet families rule out any common relative-entropy or L1 relaxation time. The universal uniform assertion is false, not merely unproved. Individual convergence is not disproved.
- Higher moment finite-time propagation and a lower obstruction of order (1+t)^(-(s-2)) to uniform entropy decay on suitable classes with a bounded initial s-moment, s>2.
- Sharp weighted linear semigroup operator norm order t^(-1/2), using the previously proved R07 upper estimate and a high-momentum Jensen spectral lower estimate.
- Actual unperturbed finite-c Bethe parity pairs at fixed density and identical N,E,P, with rigorously nonvanishing bounded Fourier-charge density variance in their stationary mixture. Does not disprove local GGE for concentrating full root measures or prove stationarity for lambda!=0.
- Necessary Cauchy spectral scaling for a positive scalar Markov decay rate, disappearing conserved atom and divergent rescaled absolute moments r>=1. No claim that the actual quantum measure converges.
- Exact local thermal equilibrium flux for the hard-core Born Euler closure, explicit isentropic Burgers simple waves and finite-time gradient blow-up. Not a proof of the nonlinear quantum or kinetic Navier–Stokes limit.

## Verification
- R07 original ZIP external SHA-256 and internal manifest checked; historical code, figures, logs and datasets byte-identical (see `results/r07_to_r08_hash_audit.log`). Only top-level manuscript, documentation and manifest updated. Earlier calculations were not all rerun or proofs independently reproved.
- `code/verify_r08.py`: PASS. Parameters beta=1, mu=0, sigma=.8; dimensionless chosen benchmark. Nonlinear initial packet loss quadrature decreases 4.5375775e-4 -> 3.0300232e-5 for R=8 -> 128; mass and energy equality tested. Analytic half-survival time 6.03442268 and entropy lower bound .087737574 at R=128, not time-simulated entropy. Bethe N=3..255 with c=n=1, Ktarget=50; max root residual 1.4552e-11. Fourier-charge variance 7.2268047e-7 at N=255. Cauchy Abel transform quadrature verified. Exact characteristic Euler simple-wave benchmark shock time 2, conservation-law residual <=8.89e-16 for t<2; finite sampling does not resolve the peak arbitrarily close to shock.
- Ordinary local Python/NumPy/SciPy, no GitHub job, no Deepnote, no interval certification or formal proof assistant; calculations are not physical measurements. Experimental figure data DOI 10.7910/DVN/KFGNRH identified; repository access failed. No calibrated experiment comparison or priority claim.
- 88 pages A4 portrait, 19 figures, 19 tables, 31 bibliography entries; two-pass LaTeX compilation with no overfull or undefined-reference warnings. All pages rasterized and page text bounds verified; title and new pages/references inspected visually. ZIP and internal SHA-256 manifest verified at packaging.

## Remaining original obligations
1. Finite-c inhomogeneous dynamical local GGE and microscopic current limit for full-root-concentrating initial states; finite-density thermodynamic many-pair form factors.
2. Volume-uniform perturbed Kubo–Mori resolvent with resonance and higher-order control at kinetic times, and identification of the actual nonlinear quantum collision law at finite c and hard core.
3. Individual full-line nonlinear entropy convergence without the assumed R07 log-odds band, and nonlinear spatial Euler/NS convergence with admissible shock selection. Uniform convergence on unrestricted fixed-moment classes is false by R08.
4. Perturbed and finite-c microscopic transport and fluctuation/path limits under defined measurement protocols.
5. Calibrated experimental comparison with the actual perturbation, observables and uncertainty.

This is a natural-principle theory, not hardware design; no device blueprint is required. No claim of complete microscopic resolution.

---
## Historical R07 and earlier ledgers (preserved)
# GHD R07 — authoritative verification ledger
Date: 2026-12-02 KST
Original finite-c microscopic quantum-to-ordinary-fluid target: **NOT CLOSED**.

## R07 analytic results (closed only at stated scope)
- Actual hard-core Gaussian antisymmetrized Born form: high-energy inward collision channel uniformly nonzero on fixed low-momentum and energy-decrement boxes. Angular Jacobian is bounded below by a constant times 1/|p|. Together with the R06 fixed compact gap and a thermal energy-translation contraction this proves full-line coercivity with weight w/(1+|p|) modulo {1,p,p^2}, and on its thermal orthogonal complement. Positive constants established analytically, not numerically certified. No uniform gap is inferred.
- Finite and strictly positive heat inverse form, integrated Green--Kubo identity and t^(-1/2) homogeneous linear norm bound for dual-weighted data; exact rank-one dissipative matrix. The bound does not imply C^{-1}J belongs to the original L2 space.
- Quantitative O(sqrt(epsilon)) prepared-data Euler norm estimate and all three scalar moving-frame diffusive envelopes for the full-line linear Born equation, proved by the weighted energy-completion resolvent method and equicontinuity. Not a nonlinear or microscopic quantum Navier--Stokes limit.
- Full-line homogeneous nonlinear Born equation: global existence, uniqueness in the Pauli box, conservation of mass, momentum, energy, entropy inequality for arbitrary finite-energy physical initial data. Proof by L1 Lipschitz estimate and cutoff removal, not extrapolation of the R06 compact-velocity result.
- Entropy bound C exp(-c t^(2/3)) for matching moments and a uniform-in-time bounded log-odds band. The band has NOT been proved invariant or obtained from a small initial norm; unconditional nonlinear convergence remains open.
- Exact stationary finite-temperature Kubo--Mori projected memory at finite regulator, using perturbed H_lambda as the conserved energy. Exact unperturbed Kubo/ordinary thermal Abel-window difference O(eta) times spectral mass. No perturbed kinetic-time uniform convergence.
- Finite-c exact conservation of the spectral root-measure distribution, quantitative H^{-s} concentration bound from Fourier-charge grid variances/biases. Does not prove concentration of arbitrary initial states or local dynamical GGE/current closure.
- Uniform mean-square increments of the actual unperturbed hard-core quasifree quantum density operator differences, and continuous modification of the limiting Gaussian field. Not sequential-measurement path tightness or perturbed fluctuation convergence.

## Verification and artifacts
- R06 external ZIP SHA-256 and every member listed in its manifest checked before extraction/copy; historical sources, code, figures, data and logs retained. Single updated cumulative manuscript PDF. No earlier numerical data or scripts deleted. Earlier calculations not all rerun or proofs independently exhaustively checked.
- `code/verify_r07.py`: PASS. High-energy test 7 x 13 x 13 x 17 configurations; maximum momentum residual 1.3767e-14, energy residual 7.2771e-12. Finest full-line Hermite quadrature 34 incoming nodes/coordinate and 256 angles, degree 9; heat-source inverse-form estimate 138586.90344 (uncertified finite polynomial projection), invariant residual 1.9895e-13. Heat-envelope finite-matrix error .3616095 -> .00321474. Kubo commutator identity max error 1.39e-16, Schur identity discrepancy 2.15e-15. Parameters beta=1, mu=0, sigma=.8; numerical values are dimensionless chosen examples, not measurements. No interval verification, formal proof assistant or external specialized solver; local Python/NumPy/SciPy only. No GitHub job, no Deepnote.
- 81-page A4 portrait cumulative manuscript, 16 figures, 17 tables, 31 references; two-pass final LaTeX compilation with no overfull or undefined reference warnings. All pages rasterized and checked for out-of-page text; title and new pages visually inspected via contact sheets. No new calibrated experimental comparison, no novelty priority claim.

## Remaining original obligations
1. Finite-c dynamical local GGE and microscopic current convergence for concentrating inhomogeneous interacting states, thermodynamic many-pair form factors.
2. Volume-uniform actual perturbed thermal projected resolvent and resonant/higher-order control at t~lambda^-2; actual microscopic collision generator at finite c and hard core.
3. Full-line nonlinear convergence without the uniform log-odds band, and nonlinear spatial ordinary-fluid limit (including shock/large-data issues if required).
4. Finite-c and perturbed microscopic transport and fluctuation convergence; measurement-protocol-specific path convergence.
5. Matched calibrated experimental data and uncertainty propagation.

---
## Historical R06 and earlier ledgers (preserved verbatim)
# GHD R06 — authoritative verification ledger
Date: 2026-12-01 KST
Original finite-c interacting microscopic quantum-to-ordinary-fluid target: **NOT CLOSED**.

## New analytic results (closed at stated scope)
- General confining-source finite-c TBA existence and uniqueness; exact relative Bernoulli entropy identity and full-line L1 root-density stability with explicit prefactor. Static GGE stability, not dynamical convergence.
- Full hard-core unperturbed force finite-time Fejer window: O(L^-1 t^2 + t^-1/2 + t^-1), joint choice t=L^(2/5). Exact bounded-regulator unitary mean-square charge-change remainder 2 |lambda| t^2 ||V|| ||F||^2/L after scaling. Not controlled at kinetic times or uniformly in volume.
- Actual Gaussian Slater-amplitude Born form restricted to any compact velocity interval: positive continuous loss, Hilbert--Schmidt gain/cross kernel (logarithmic diagonal majorant), exact three-dimensional kernel, positive local gap by compactness. No certified numerical gap lower bound.
- Full-line weighted coercivity and weak Poincare inequality via local gaps, preserving the proven zero uniform gap. No asymptotic lower bound on the local gaps and no finite full-line transport coefficient proved.
- Global small-data exponential relaxation for the nonlinear spatially homogeneous compact-velocity fermionic Born equation with matching three moments. No full-line nonlinear relaxation or quantum kinetic-limit claim.
- Full-line linear Born transport on the spatial ring: strong Euler convergence on positive compact time intervals for arbitrary L2 initial data, and from time zero for prepared data. Approximate correctors require only dense range of C on the orthogonal complement; no spectral-gap or Markov approximation invoked in this effective equation. Sound speeds 0, +/-2 sqrt(m4/m2).
- Actual unperturbed continuum hard-core quasifree state: finite-dimensional ordered multitime density characteristic functions converge to a commuting Gaussian field with O(sqrt(epsilon)) error for fixed tests and times. No path tightness, non-Gaussian preparation theorem, or perturbed fluctuation claim.

## Numerical and artifact verification
- R05 ZIP SHA-256 and every internal member hash verified before copying. Old sources, code, data and logs retained; old scripts not all rerun and prior proofs not independently exhaustively re-proved. Updated single cumulative PDF (no old manuscript PDFs in ZIP).
- `code/verify_r06.py`: PASS. 11-dimensional compact-velocity Galerkin basis, up to 26^3 incoming quadrature nodes and 144 angular nodes. Max invariant residual 3.20e-14. Finest positive Ritz value 1.161222017544e-5, not a continuum gap lower bound; max Ritz value 2.791936271393e-4. Normalized finite-basis Euler error .3349608 -> .1041578. Full-line numerical sound speed 2.7549058852567. Nonquadratic finite-c TBA source, 801-node test: max KL identity discrepancy 2.48e-15. Two-time quantum determinant at grid size 128 -> 1024: characteristic-function error 2.814097e-3 -> 4.562013e-4. Three-level independent Dyson remainder test passed. No interval certificate; chosen dimensionless parameters, not measurements.
- 69-page A4 portrait cumulative PDF, 14 figures, 15 tables, 31 references. Two-pass final LaTeX compilation, no overfull or undefined-reference warning. Every page rasterized and text bounds checked; title and new sections visually inspected via contact sheets. No new physical measurements or experimental fit.
- Internal Python/NumPy/SciPy only. No specialized external solver required or used; no GitHub operation, no Deepnote. No formal proof checking or claim of novelty priority.

## Remaining original obligations
1. Dynamical finite-c local GGE and microscopic current convergence for concentrating interacting initial data.
2. Uniform finite-c thermodynamic many-pair matrix elements, resonant blocks and actual perturbed projected resolvent/higher-order control on t~lambda^-2 (even at hard core).
3. Actual quantum kinetic limit and finite-c collision law; explicit full-line weighted gap tail and nonlinear relaxation for the effective hard-core Born equation.
4. Nonlinear full-line fluid limit, finite transport coefficients and microscopic weak-breaking nonlinear/dynamical fluctuation limits. Unperturbed multitime finite-dimensional distributions established, path tightness not established.
5. Calibrated experimental comparison in cold gases and magnetic systems.

---
## Historical R05 and earlier ledgers (preserved verbatim)
# GHD R05 — current authoritative verification ledger
Date: 2026-12-01 KST
Overall original finite-c interacting quantum-to-ordinary-fluid target: **NOT CLOSED**.

## R05 mathematical results (closed at stated scope)
- Tonks–Girardeau hard-core endpoint: exact Bose–Fermi mapping for the same Gaussian three-anchor multiplication perturbation. Exact antisymmetrized triple amplitude; Gaussian bounds; almost-everywhere nonzero on every nondegenerate incoming elastic circle. Not a uniform positive pointwise lower bound.
- Parity resonance I=(-2,-1,3), I'=(-3,1,2): exact integer identity P(z)=z^2(1-z)^3 R(z), all 48 coefficients strictly positive. Nonzero for every finite L,sigma>0 at c=infinity. At fixed N=3,L,sigma, analytic continuation of the actual finite-c Bethe matrix element is nonzero for sufficiently large c and all c>0 outside a possibly discrete zero set. No finite-density uniformity claimed.
- Full unperturbed hard-core grand canonical force spectrum (two- and three-pair channels), including coherent spectator interference and the Bernoulli variance. Correct parity-dependent ring twists, parity conditioning error exponentially small. Bounded-Lipschitz convergence O(1/L) for h in C^2 with bounded h''. Three-pair density 1/2-Hölder at zero, two-pair Abel contribution O(eta), full joint error O(L^-1 eta^-2 + eta^1/2 + eta); eta=L^-2/5 yields O(L^-1/5). No replacement of exact perturbed projected resolvent justified by this result.
- Exact full measurable nullspace span{1,p,p^2} of the hard-core Born form on L^2(f(1-f)dp), not merely smooth kinematic invariants. Bounded positive operator; high-momentum loss <= C/(1+|p|); gap infimum zero on noninvariant subspace. No uniform exponential rate; weighted lower coercivity and actual kinetic limit remain open.
- Fermi entropy production and classification of finite-density zero-production states of the explicitly defined nonlinear Born equation, subject to regularity/integrability of the expressions. No nonlinear dynamical convergence asserted.
- Continuum hard-core unperturbed microscopic Euler theorem for an explicit anti-Wick quasifree preparation: O(epsilon) local covariance convergence, exact transported mode GGE, density/current. Equal-time macroscopic smeared density CLT with variance (2pi)^-1 integral b^2 n_T(1-n_T). Not general non-Gaussian relaxation, finite-c propagation or a multi-time fluctuation process.

## Reproducibility and decisions
- R04 original ZIP SHA-256 and every internal member hash verified before copying. R01–R04 source and all previous numerical/interval files retained; prior runs not all rerun or independently formally checked. Single updated cumulative PDF, no old PDFs in ZIP (figure PDFs retained).
- verify_r05.py PASS. Exact integer polynomial expansion/division. 1024 random shell examples check antisymmetry/Hermiticity and constraints (maximum amplitude symmetry error 7.14e-15). Independent 128-dimensional projected Fock test: direct force window 7.732046318149842e-9, channel sum 7.732046318149844e-9, absolute difference 1.6543612251060553e-24. Mesh cutoff 4, 49 modes, 3,070,752 momentum-selected disjoint triple transition pairs. Continuum coarea g0 estimate 2.8233744234262007e-8 at 36^3 incoming nodes, 160 angles, incoming cutoff 6; not a rigorous interval enclosure. Gaussian local kernel maximum sampled error 0.0169688 at epsilon=.2, 0.00114565 at epsilon=.0125. All new numerical parameters chosen as dimensionless benchmarks (beta=1,mu=0,sigma=.8,h=sin(.7p)), not measured or calibrated. No numerical simulation of perturbed quantum kinetics.
- 59-page A4 portrait cumulative PDF, 12 figures, 12 tables, 30 references; two-pass LaTeX compilation without overfull/undefined-reference warnings; all pages rendered, contact sheets inspected and text bounding boxes checked. New code used existing Python, NumPy, SciPy and exact integer arithmetic; no specialized external solver needed or used, no GitHub operation or formal solver certificate. No experimental data fit or novelty priority claim.

## Unresolved original target
1. Finite-c dynamical local GGE/current closure for concentrating interacting initial states.
2. Finite-c thermodynamic many-pair form factors and uniform control of all resonances and exact perturbed projected resolvent. The hard-core second-order spectral theorem does not control all higher-order correlations.
3. Actual weak-coupling kinetic limit (even hard-core), finite-c collision support/nullspace, weighted lower relaxation bounds and nonlinear thermal convergence.
4. Actual joint nonlinear hydrodynamic and dynamical fluctuation limits under weak breaking; matched cold-gas and magnetic-system data comparison.

---
## Historical R04 and earlier ledgers (preserved verbatim)
# GHD R04 — current authoritative verification ledger
Date: 2026-11-29 KST
Overall interacting microscopic quantum-to-fluid target: **NOT CLOSED**.

## R04 analytical results, closed at stated scope
- Actual repulsive Lieb–Liniger finite-density Bethe backflow: |delta k| <= 2*pi*m/L for unchanged labels; reference added roots and linear backflow have explicit volume-uniform errors. Fixed m, finite c>0, N/L bounded. Charge remainder O(1/L) with explicit constants for bounded derivatives; continuum stability in bounded-Lipschitz distance; quadratic-energy convergence for uniformly integrable first moments and converging endpoints. Exact total-momentum identity.
- Global strict dressed dispersion convexity: v'(k) >= 2/(1+2n/c), d²e/dp² >= 2/(1+2n/c)^2. No rapidity cutoff in the velocity inequality. Dressed excitation energy interpretation uses finite second moment.
- Exactly three smooth additive invariants for all kinematically allowed dressed three-body shell motions: 1, p, e. Via dressing this corresponds to bare charges 1,k,k². Not a proof of actual transition support, of actual collision nullspace in an unrestricted function space, or of coercivity.
- Boolean Möbius connected charge cancellation up to explicit O(1/L) finite-size remainder. Does not establish connected operator matrix-element estimates.
- Explicit distinct admissible Bethe root densities with identical polynomial charge moments, and moment determinacy on the exponential-tail class. Stationary mixed-number-sector counterexample to unrestricted convergence to a single clustering GGE. Concentrating fixed-density dynamical GGE remains unsolved.
- Exact finite-volume unperturbed force spectrum and Lorentzian window error theorem with explicit BL and Hölder terms; nonzero fixed-volume resonant atom from R03. This does not verify those uniform hypotheses for the actual finite-density force, nor the perturbed resolvent.
- Exact perturbed microscopic density response f-sum and positive-frequency tail bound. Thermal canonical Gibbs state, parity, specified Gaussian interaction; no experimental fit or linewidth theorem.

## R04 reproduction and numerical checks
- R03 archive SHA-256 and all member hashes verified before changes. R01–R03 code and numerical files retained unchanged; prior computations were not rerun in R04.
- New verify_r04.py PASS. 12 actual Bethe benchmarks, N=17,33,65,129,257,513; m=1,3; chosen dimensionless c=1, L=N. All finite-volume root/charge bounds, momentum, derivative and connected-shift tests passed in ordinary floating point. Largest root residual 9.10e-13; largest direct momentum error 2.49e-14. At N=513, m=1 scaled backflow discrepancy 0.00235627789094; m=3 discrepancy 0.00765046584899; mixed shift 0.00246063828325. Minimum numerical dressed derivative over sampled grid at N=513 is 1.73415471195, rigorous global lower bound 2/3. Analytic estimates deliberately conservative. Lognormal normalized signed moment quadrature maximum error 4.995e-10. Synthetic spectral example is not a quantum calculation. Versions in verification_r04.json. No new interval/solver certificates.
- Single cumulative English PDF: 49 A4 portrait pages, 10 figures, 10 tables, 28 references. Compiled twice without overfull/undefined reference warnings, rendered every page, contact sheets inspected, all text blocks within page bounds.
- No external solver needed or used; no GitHub access/write/run attempted. No new laboratory data. Novelty priority and peer review not established. Prior proofs preserved, not freshly independently formalized.

## Remaining four interacting limits (not resolved by R04)
1. Dynamical local Bethe/GGE convergence for physically concentrating finite-density interacting initial states, including current closure.
2. Operator-dependent thermodynamic form factors for the Gaussian three-body perturbation, full resonant-block control, uniform exact force and perturbed projected-resolvent bounds.
3. Actual quantum collision limit with verified transition support, full nullspace and weighted relaxation/coercivity (kinematic classification alone insufficient).
4. Quantum joint thermodynamic/weak-breaking/long-time nonlinear fluid and higher-order fluctuation limits. Matched calibrated experimental comparison, including the separate multi-species spin system, also outstanding.

---
## Historical R03 ledger (preserved verbatim)
# GHD R03 — cumulative verification ledger
Date: 2026-11-28 KST
Overall target: **NOT CLOSED**. Goal: complete microscopic interacting quantum-to-fluid limit, not an arbitrary percentage score.

## Source integrity and reproduction
- Original R02 archive SHA-256 verified; all 28 original member hashes checked successfully before changes.
- R01 and R02 scripts rerun in R03; both passed. The two regenerated verification JSONs exactly equal those in the original R02 archive. Existing theorem content is preserved, not independently machine-formalized.
- R03 ordinary numerical script passed; both independent 40-digit interval quadrature scripts passed. Numerical data in R03 are chosen benchmark parameters, not fitted experiments.

## Newly closed at the stated scope
1. Full-line quadratic thermal TBA: explicit order interval, contraction, uniqueness among bounded corrections, continuum tail bound, unique Yang–Yang variational minimizer, Gaussian rapidity tails and bounded correction for dressed velocity. Does not prove dynamical GGE.
2. Actual repulsive interacting Hamiltonian: extensive ground-state bound at fixed density, E/L <= pi^2 n^3(1-N^-2)/3 + lambda pi sigma^2 n^3 for lambda >= 0; exact perturbed-energy conservation and positivity bounds. Not a uniform charge-memory variance estimate.
3. R02 finite N=3 off-shell matrix element: interval enclosure [0.14198612773588568,0.1419861353158503]; strict rational-decimal certificate (0.14198612,0.14198615). Exact rational Bethe and Legendre root signs, interval weights/complex wave evaluation and analytic integration/truncation errors included.
4. NEW exact on-shell interacting Bethe pair: I=(-2,-1,3) and I'=(-3,1,2), E and P identical by inversion; Q3 eigenvalues opposite, Q3 in [7.2289026468738316,7.2289026468747] for I. Matrix modulus enclosed in [0.1457105500054697,0.1457106442671381], strict certificate (0.1457103,0.1457109). Root radius < 1e-11 (approximately 1.9554e-14); all 36,864 quadrature nodes and arithmetic bounded by the stated method. Nonzero restricted commutator and coherent lambda^-1 dynamics proved for the full finite energy block; no two-state-only assumption.
5. Exact necessary-and-sufficient scaled projected-resolvent criterion for compact-time convergence to the Markov semigroup on a common finite charge space. Fixed-regulator nonresonant all-time O(lambda) stability for charges scalar on each unperturbed energy eigenspace. Actual interacting joint limit not demonstrated.
6. Uniform small-data lifespan of finite velocity relaxation PDE using equilibrium-adapted block symmetrizer. H^s energy bound for s>=3, micro defect O(epsilon) in H^(s-1), Euler approximation O(epsilon) in H^(s-2), integrated relative entropy O(epsilon^2) for well-prepared data before the common smooth time. Not a quantum kinetic limit or arbitrary-data shock theorem.
7. Published atom-chip, Bragg-quench and dipolar-cradle observable references checked; public figure data DOI identified (retrieval failed). No new measurement or matched quantitative experimental fit.

## Numerical checks (new)
- TBA c=beta=1, mu=0, C=6: continuum cutoff bound <2.62e-23 at R=8 (does not include discretization). Nyström R=10, dx=.025 gives density .280377113465838 and energy density .166393574546577; discrete residual 1.45e-14.
- Macro-micro cross-block residual 6.01e-17; transport symmetry residual 4.44e-15; largest eigenvalue of symmetrized microscopic derivative -0.45340050018628686.
- Well-prepared finite-network mean entropy at t=.18: 2.6996707438853063e-7 (epsilon=.02) and 1.786345964002965e-8 (epsilon=.0025); maximum entropy refinement difference 5.85e-17. These are numerical refinement checks, not rigorous time-discretization error estimates.
- Three-level nonresonant test confirms uniformly small charge changes for smaller coupling, not the original continuum model.

## Remaining obligations, all kept explicit
- General finite-density interacting local Bethe-state dynamical convergence and current closure. Published GHD well-posedness and restricted wave-packet derivations do not settle arbitrary microscopic initial data.
- Thermodynamic finite-c form factors with state-dependent occupation/density and full resonant block control, uniform exact scaled projected-resolvent convergence, including the appropriate exact energy projection.
- Actual interacting quantum collision operator and its nullspace, relaxation/coercivity bounds; R01/R02 finite and continuous classical collision operators cannot substitute for it.
- Quantum joint volume/weak-breaking/long-time nonlinear hydrodynamic limit, higher-order and anomalous fluctuations; larger-data classical theory/shocks if required.
- Matched calibrated experimental data and quantitative comparisons for the actual microscopic perturbation, including magnetic-system-specific Hamiltonian and observation map.

## Execution and layout
Local Python/SciPy/SymPy/mpmath only; no external solver. Prior archive and results validated. Interval certificates rely on specified interval arithmetic implementation and proved analytic remainders, not formally verified arithmetic. Ordinary numerical output is not interval-certified. Paper not peer-reviewed; novelty priority unestablished. PDF compiled twice with no overfull/undefined reference warnings, 40 A4 portrait pages, 9 figures, 8 tables, 26 references; all pages rendered, contact sheets inspected, text blocks checked within page bounds.
