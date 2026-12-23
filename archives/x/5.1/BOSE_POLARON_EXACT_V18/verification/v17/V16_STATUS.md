# Bose polaron V16 — verification ledger, 2026-12-11 KST

## New proved results (stated scopes)
1. Fixed scattering length a>0: repulsive Gaussian coupling tends to 2πa/μ in the broad range limit and σ² log λ→a²/2 in the narrow range limit. The broad ideal-bath RF law collapses to a point; the narrow variance diverges. Scattering length alone does not fix microscopic RF moments.
2. Finite N,L>2a, bounded interacting bath: hard-core Dirichlet spectral convergence at fixed twist, H¹ ground-state convergence, reduced-resolvent and momentum-Hessian convergence. Strict M<M_D,e<M+Nm along a coordinate axis, not a thermodynamic uniform bound. Finite-energy RF spectral mass equals the initial cavity probability, with complement at infinity.
3. Ideal zero-temperature bath, thermodynamic limit first: mobile hard-sphere Wiener-sausage Laplace law. Finite-energy mass exp(-4πρa³/3). Static exact shifted Lévy spectral density, no edge atom; mobile deterministic Laplace and spectral-edge bounds via Jensen and the Peres–Sousi Wiener-sausage inequality. This is a separate range-scaling endpoint, not arbitrary fixed-range interacting bath.
4. Trimer exponential localization with R=2000 and E_D(R)-E_3<1.49e-13, using the inherited binding upper certificate. Interior eigenvalue NOT computed. Actual trimer interval remains [-0.050,-0.00017812).
5. Absolute escaped-weight nonidentifiability from normalized window-only spectrum, with measurement requirements specified.

## Executed numerical checks
- v16_exact_bounds.py: standard-library exact rational Machin π, Taylor exp and integer square-root intervals; Agmon and hard-sphere deterministic bounds. Updated rational results and earlier conservative MC errors recorded.
- v16_hard_sphere_mc.py: 4096 static and 4096 mobile independent ideal draws, 512 time steps, Poisson particles in B_8, linear-interpolation and Gaussian bridge bounds; 99% simultaneous Hoeffding intervals under independent ideal samples. RNG/rounding not interval-certified. Static result agrees with exact formula; mobile interval intersects deterministic bounds. Crosscheck JSON recorded.
- V15 all 267 entries SHA-256 verified. Previous numerical certificates, codes, published 2025 data and blueprint preserved; not all earlier computations rerun. No new specialized external solver necessary, no Deepnote, no new GitHub run. CAM.134561 remains inaccessible; 2025 data are processed measurements.

## Remaining original target — NOT CLOSED
- General fixed-range interacting zero-temperature insertion energy limit and uniqueness, and interacting critical/condensed thermal RF law: not proved in V16.
- Thermodynamic dressed effective mass: finite-volume hard-core endpoint proved; uniform infrared control and genuine dressed branch unresolved.
- Generic fixed-coupling quasiparticle poles and intrinsic linewidths: static ideal hard-sphere continuous spectrum only; generic pole/resonance unresolved.
- General fixed-range interacting bulk BEC at low temperature and zero-temperature transfer: not proved in V16.
- Narrow trimer eigenvalue enclosure: exponential cutoff error proved, actual finite-domain spectral computation and physical multichannel coupling/recombination rates remain open.
- Dense fixed-range interacting thermodynamic real-time law: not proved or newly simulated; new computations are ideal hard-core scaling.
- Experiment: existing 2025 processed data retained; CAM.134561 2026 data still inaccessible; absolute oscillator-strength, independently calibrated range, covariance, same-Hamiltonian fit and apparatus validation missing. V15 blueprint retained, no fabrication or measurements.

## Publication/reproduction
- English cumulative TeX and 109-page A4 PDF. New sections rendered; every page's text boundary checked. Legacy hyperref PDF-bookmark token and amsmath warnings remain, no overfull box or unresolved reference in final compile.
- New numeric choices a=m=M=1, rho=0.05, R=8, bridge radius 0.3, and trimer localization parameters selected for mathematical benchmark; not fitted experimental values.
- No claim of 100% general solution or energy-conversion efficiency. Previous manuscript preserved as separately supplied V15 original. Overall NOT CLOSED.
