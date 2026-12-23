# Bose polaron V14 — verification ledger, 2026-12-04 KST

## Proven extensions in the stated scopes
- Canonical mobile ideal-bath thermal RF work law at every strictly subcritical positive density, all finite repulsive couplings, finite impurity mass, including reciprocal-lattice momentum transfer and real-time characteristic-function convergence on compact intervals. No low-activity cutoff beyond z<1. This is not the fixed-range interacting bath.
- Static ideal-bath canonical insertion free energy at all densities and every fixed positive temperature, including the critical point and the condensed phase; static ideal condensate density in the coupled ground orbital and constant orbital. Exact capacity/thermal-cycle decomposition.
- General microscopic interacting-bath momentum-resolved injection centroid and variance rules, for an independent free initial impurity. Centroid curvature equals bare inverse mass, not dressed mass.
- Global second-frequency-moment optimum (sine pulse, H^1_0) and separate fourth-moment optimum (clamped mode, H^2_0) for normalized real weak-probe envelopes of specified finite duration. Neither is an overall physical efficiency.

## Executed V14 numerical work
- v14_thermal_normal.py: 800,000 direct moving/static exchange-loop samples and 200,000 independent static exponent-estimator samples; ideal normal bath, beta=m=M=sigma=1, g=50, z=0.9, cycle cutoff 256 with explicit tail. Eight simultaneous 99% Hoeffding intervals plus separate static interval; stochastic confidence assumes independent ideal samples, not interval-certified floating RNG.
- v14_momentum_thermal.py: 600,000 kicked response samples and 100,000 free check samples, six simultaneous 99% intervals for observables in [-1,1], free analytic cross-check. V14 total 1,700,000 path draws including the free and static checks. No actual time-domain experiment or dense interacting simulation claimed.
- v14_static_bounds.py: rational certificate for static condensed ideal bath at rho=1/4, beta=m=sigma=1, g=50: 1.638923775293 <= insertion free energy <= 10.486440175607. Conservative bounds, not a narrow numerical energy determination.
- v14_pulse_design.py: exact rational root bracket 4.7300407448627 < b1 < 4.7300407448628, finite FFT moment cross-checks, synthetic convolution variance check, processed metadata from 268 official RF entries, functional experimental blueprint. FFT is a numerical check, not interval arithmetic. Counterfactual sine-pulse widths do not refit the actual spectra.

## NOT CLOSED — original research target
1. Unique zero-temperature insertion energy for general fixed-range interacting bath at fixed density, and dense interacting thermal law.
2. General thermodynamic dressed branch and effective-mass curvature with uniform infrared control. Kicked centroid is not this quantity.
3. Generic microscopic pole/resonance existence, analytic continuation, and intrinsic quasiparticle lifetime.
4. BEC of general fixed-range interacting bulk bath, and unconditional zero-temperature transfer. Static ideal result does not prove these.
5. Narrow trimer bracket and physical multichannel recombination. V13 bracket [-0.050,-0.00017812) retained, not rerun or improved in V14.
6. Dense interacting thermodynamic real-time convergence and mobile condensed-phase law; no unconstrained numerical inverse Laplace lifetime inferred.
7. CAM.134561 2026 data acquisition, raw shot-level covariance, calibrated same-Hamiltonian fit and hardware validation. Official PRL article and Cambridge relationship reconfirmed; dataset not obtained. Prior GitHub 404 provenance retained.

## Reproduction and scope decisions
- All 219 V13 manifest entries passed before modifications; previous code, data, logs and certificates retained. V13 manuscript is the authority input; no older complete ZIP deleted. Redundant previous PDF and duplicate cumulative TeX omitted in new slim package only. No exhaustive rerun of older numerical work.
- Four new scripts actually executed with local Python/NumPy/Numba/SciPy and exact standard-library arithmetic. No specialized external solver needed, no new GitHub run or Deepnote run claimed.
- Analyst-selected dimensionless benchmark and illustrative 39K experimental configuration, not measured or fabricated hardware. Blueprint specifies functional interfaces, not a validated electrical/optical hardware build. Original spectral theory research is not a device fabrication paper.
- Independent numerical and analytic checks have different evidentiary scopes; statistical errors are not deterministic floating-point enclosures. No independent peer-review claim.
- PDF compiled in two passes; 96 A4 pages, no overfull/undefined errors reported, all-page text boundary check zero flags, pages 85–96 rendered and inspected. Overall NOT CLOSED. The exact pulse variational optima are CLOSED within their stated objectives only.
