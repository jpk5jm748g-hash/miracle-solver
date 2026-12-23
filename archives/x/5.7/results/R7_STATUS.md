# R7 cumulative proof and simulation ledger
25 November 2026 (KST) | Han Jae Jun | Chungnam National University

## R1–R6 provenance and audit scope

- Source: R6 ZIP SHA-256 `2e71b06ea716ef1d35bbc36b236312a77460ae5da32ac786a4871ac1486f6d39`. All 67 payload checksums verified. 63 prior payload files remain byte-identical. The R6 ledger is retained verbatim in `results/R6_STATUS.md`.
- Original scientific sections, equations, figures and data retained; the previously ambiguous phrase “negative-frequency-absorption-weight lines” is clarified as negative weights at positive transition frequencies. Abstract, title subtitle, conclusion and availability statement updated to reflect actual R7 scope.
- Reviewed the source definitions, proof scopes, historical validation logs and R6 handoff list. Prior runs are not represented as newly executed. R7 does not certify every floating-point historical result or every cited external paper.

## Seven research tasks: cumulative disposition

1. Microscopic electron–electron / electron–phonon Hamiltonian: CLOSED as a defined Hubbard–Holstein family, including all independent local modes. Material-specific coefficients not derived.
2. Gauge covariance, link phases, local continuity and work ledger: CLOSED under the stated model and gauge conventions; explicit orbital-exchange seam. Numerical gauge reassembly in the R7 finite model passed.
3. Time-dependent dynamics and observables: CLOSED for the stated finite and local thermodynamic dynamics. Kubo signs, stationary spectral weights, Abel-regularized bulk limit at strictly positive resolution, and cutoff error formulas established. The unregulated dc limit is separate.
4. Photoinduced phase diagnostic: CLOSED as a definition and quantitative sufficient spectral criterion; OPEN as a proof that the homogeneous interacting 3D pumped state satisfies it. Finite doublon or finite-resolution response does not itself prove a Mott phase transition.
5. Pump thresholds and optimal control: finite-model threshold scans retained; R7 exact finite-sector feasible reduced-field control and general existence/lower bound established. Global constrained optimum, bulk threshold, and actual-material fluence remain OPEN.
6. Thermal/nonthermal discrimination, energy flow and recovery: CLOSED within the energy-matched finite-sector comparison and stipulated detailed-balance bath; no material relaxation or device-temperature prediction. New all-mode cutoff/energy ledger does not assume thermalization.
7. Photoemission/optical interface: CLOSED for the defined local probe and specified ideal thin-sheet geometry; experimental calibration, measured transitions, and device efficiency OPEN.

## R7 exact results — CLOSED in stated domains

- Uniform atomic-limit charge gap U-2 sum(g_j^2/(hbar Omega_j)); finite hopping perturbation bound and seam energy/free-energy density estimate. The hopping norms in the charge-gap bound need not be volume independent.
- With the R6 local-dynamics hypotheses and local initial-state convergence, response to uniform probe has a thermodynamic Abel transform for every fixed eta>0. Intensive spatial average also needs convergence of averaged local expectations (e.g. homogeneous states/couplings). Polynomial LR bound C(1+u)^4 and explicit exponentially regulated discarded-time tail. No eta=0 interchange.
- Sufficient stationary signed-spectral criterion: finite signed measure on [0,infinity), no zero atom, density >=c>0 near zero, bounded total variation => liminf dc >= pi*c/2. If zero atom D is present then eta times the Abel transform tends to D. Neither existence of a stationary thermodynamic pumped state nor its positive near-zero spectral density is inferred from R6/R7 finite data.
- All-mode oscillator occupation cutoff, common all-vacuum initial vector: set B^2=sum |g_j|^2||X_j||^2, a=BT, p=a^M/sqrt(M!), q=sqrt(M)*a*p/(M+1). Full-state error <=p+q, projected error <=q and any commuting bounded electronic observable error <=||O||(2q+p^2). General finite-support moment formula also derived; R6 selected-mode leakage quadrature is not retroactively interval-certified.
- Finite-duration H1_0 control minimizer exists for nonempty closed target; optional closed amplitude/derivative constraints; F>=W_*^2/(TJ_*^2). R7 archived 40-segment decimal nodes exactly certified with 800 steps, 34th degree and 100-bit outward rounding: final physical state error <=1.152e-11, target doublon mismatch <=4.254e-8, kinetic excess <=.018999865306 t_h. Exact rational field functional F7=2.254827785036007 (rounded decimal); F5/F7=650.79728559239 (rounded decimal). This is a feasible witness under relaxed internal-energy ceiling, not global field-optimality or unchanged exact R5 kinetic saturation.
- Thin-sheet Maxwell time-domain local-to-incident-field identity, exact work ledger and one-sided absorption fraction <= n1/(n1+n2), under nondispersive lossless half-spaces, no magnetic sheet current and normal incidence. Equal counterpropagating inputs plus matched sheet conductance is a constructive zero-outgoing-field condition, not a claim that the simulated material realizes it.

## R7 new numerical checks — PASS

- Finite six-dimensional symmetry-sector Lehmann/Abel expression vs independent time quadrature: maximum absolute difference <=4.76e-10 across 15 tests. Tail separately bounded analytically. Numerical quadrature and spectral line values not interval-certified.
- New 115,830-dimensional cube: 8 cells, 16 spinless orbitals, 8 fermions, all 8 local phonon modes, global occupation cutoff <=1, x orbital-swap seam, three static twists pi/2, U=8, g=.01, Omega=1. Not the spinful R6 cube. Common electronic ground candidate times oscillator vacuum, finite g present at t=0; compare unpumped background. Pumped D=.08228500954 vs unpumped .08061826439, difference .00166674515. Integrated work .39936765269, driven ledger residual 2.27312e-10, gauge Frobenius residual 3.71154e-14. Analytic full-vs-exact-projected state cutoff bound .002323082, single-D cutoff bound 6.2900e-5, two-run difference cutoff bound 1.2580e-4. These do not include numerical integration error; a rigorous full-simulation interval remains OPEN.
- R7 field optimization: F=2.254827785036007, D_final=.24492886267325842, T_excess=.018999865311845276 by independent ODE, W_integrated=5.176958429140802, work residual 1.276e-11. The exact state certificate, not the floating-point ODE, gives the sharper certified endpoint bound above. Internal minimum/work ratio .99632991735; not optical efficiency.
- Four new R7 scripts actually executed; all assertions passed. Final multimode script rerun after adding sharper analytic cutoff estimates. Prior code and historical outputs hash-verified, not rerun this revision.

## Exact remaining local interfaces (NOT CLOSED)

A. Fixed nonzero hopping homogeneous half-filled three-dimensional initial Mott charge gap: need liminf of E(V+1)+E(V-1)-2E(V)>0, uniformly in volume. Atomic gap and extensive perturbation bound do not imply it. Need a bulk ground-state construction with suitable convergence.
B. Photoinduced stationary transport: need construction of the post-pump thermodynamic state and proof of nonnegative ballistic weight or strictly positive low-frequency spectral density/regular dc response in the correct order of limits. Fixed-resolution convergence does not supply the eta-downarrow-zero lower bound. No finite-cluster stiffness inference.
C. Quantitative all-mode spinful/multiorbital homogeneous material dynamics: R7 all-eight-mode benchmark is spinless and finite, while R6 spinful benchmark retains a selected mode. Material couplings, all-mode spinful finite-volume convergence, validated numerical trajectory error and measured recovery remain to be established.
D. Global control: the rigorous lower bound and feasible reduced-field witness do not coincide. Need a matching lower bound/global minimum under specified bandwidth, peak field, duration and incident-field constraints and actual optical coupling. No 100% efficiency assertion.
E. Experiment: need actual Hamiltonian/material/optical parameters, measured time-resolved photoemission and complex conductivity, incident fluence, heating/recovery ledger and measured dc response for a specified sample. Model results are not experimental observations.

Status: ALL FIVE R6 HANDOFFS ADDRESSED BY R7 THEOREMS OR BENCHMARKS; R7 LOCAL THEOREMS AND CERTIFIED FINITE-CONTROL WITNESS CLOSED; HOMOGENEOUS 3D BULK MOTT TRANSITION AND GLOBAL MATERIAL/DEVICE OPTIMUM NOT CLOSED.
