# ICO R04 — cumulative verification ledger
Date: 2026-12-02 KST. **Overall physical research target: NOT CLOSED.**

## Prior cumulative basis and audit
R03 SLIM CUMULATIVE ZIP: all 19 listed entries verified with SHA-256 before revision. R01, R02, R03 verification scripts rerun and passed. All earlier theorem derivations retained in R04.tex; updated closure table and conclusion. Prior external run record preserved as provenance, not a passed external verification. Earlier PDFs and TeX omitted from slim archive (R04 is cumulative).

## CLOSED mathematical obligations (precise scopes)
- R01–R03: finite-dimensional channel/comb/process construction; exact switch-support separability; exact one-use fixed-order comparator (6+sqrt(2))/8; arbitrary control-channel optimum; Bell readout and independent loss/dephasing frontier; fixed-amplitude complex Fourier SDP; causal separation from causal inequality; logical permutation access, independent-hazard preparation frontier and exact experimental acceptance.
- R04: exact optimum for any common joint Pauli error channel on control and target (untouched reference allowed), including common erasure. No factorization of error probabilities needed.
- R04: exact attained distribution-unknown minimax value max(1/2,1-2 epsilon/3), rational fixed decoder and matching adversarial distribution. Strict ideal-survival threshold epsilon < 3(2-sqrt(2))/16. No small-error approximation.
- R04: common arbitrary CPTP post-channel with characterized accessible Pauli twirling, fidelity threshold and calibration rule; the minimax upper bound is matched by a Pauli adversary. Does not assume that arbitrary intra-oracle memory is a common twirlable channel.
- R04: 256-dimensional process, 272-dimensional common-vacuum extension, exact analytic validity and task-specific global witness. General calibrated effective-channel optimum expressed by diamond norm (no unspecified generic numerical instance claimed solved); explicit Choi-distance and isometry-error certificates.
- R04: unitary-branch environmental factorization and common-environment collinearity criterion; counterexample showing separate reduced-channel tomography cannot establish order coherence. Label-dependent relative phases cannot be corrected by knowledge of the hidden label.
- R04: all complex positive semidefinite lossy kernels for the Fourier phase-code model, free initial amplitudes: exact lambda_max(K+I-diag(eta))/m, Fourier readout with conjugated top eigenvector, perturbation bound. Fourier promise and accessible phase code must be supplied, not claimed for all arbitrary permutations.
- R04: finite-mode number-preserving shared-module hub; exact serial bounded-diameter transfer time and energy-uncertainty action, no wall-plug optimum. Straight ideal coax TEM Maxwell and energy ledger, not curved-guide full Maxwell/QED solution.
- R04: quadratic differential spectral phase Gaussian integral, each-arm propagated guard feasibility and exact bandwidth optimum by endpoints/cubic roots. Explicit envelope-tail and positive-frequency approximation scope; fixed loss and phase-noise models. Not actual chip performance.

## Actual local checks
See verification_r04.json: exact Fraction dual/adversary, 76 rational budget checks, symbolic dispersion derivative; 13 sampled joint Pauli distributions and 8 random CPTP twirls; 50 random lossy kernels; 16 independent Gaussian quadratures; 27 hub address blocks. Maximum normalization 2.78e-16, direct-output 1.40e-16, optimum score 2.23e-16, robust score 1.67e-16, twirl 8.34e-17, Gaussian integral 6.74e-16, transfer 4.45e-16. Floating-point diagnostics, not formal interval certificates. Tiny negative process eigenvalue is roundoff (analytic PSD proof).

## OPEN (cannot infer from the supplied inputs)
- A concrete physical platform, material/dispersion/boundary/interface data, full device Maxwell/QED simulation, control implementation, aligned-environment and inactive-port calibration, and independent slot semantics; actual arbitrary intra-slot/hidden correlated memories require their own characterization and, if necessary, revised null interface.
- Full energy/time Pareto and physical resource parity at measured driver, detector, preparation, reference, and N^2 site-time-window costs. Query optimum is not universal hardware optimality.
- Actual experimental observations, no-discard acceptance, independent replication, priority/novelty relative to all prior art, verified author details and submission declarations.

## Execution and decisions
No external specialist solver required: closed-form finite algebra and basic local NumPy/SymPy suffice for these stated results. GitHub and Deepnote were not invoked or modified; no commit SHA or external execution is asserted. Illustrative survival 0.98, D0=+20 ps^2, D1=-20 ps^2, h=20 ps, phase SD 0.1 rad are chosen model parameters, not measured inputs. Verification JSON also includes an injection-only tolerance example, distinguished from the actual propagated guard example; the latter is the manuscript's physical-envelope example. The 100% ideal score is not an attained hardware efficiency. The common post-noise/wrapper, untouched references, Fourier-code, coupled-mode, Gaussian envelope and spectral-control assumptions are explicit. No priority claim or peer review claim. Overall NOT CLOSED.
