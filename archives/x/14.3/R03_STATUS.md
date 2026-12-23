# R03 status — 2026-12-01 (KST)

GLOBAL: OPEN — synthetic model, not an experimentally qualified device.

## Mathematically CLOSED within stated domains
- Finite square Gaussian aperture, exact constant-temperature saturating column flow, projected-mode energy ledger with warm losses.
- Strict concavity in circulating power at fixed temperature, monotonic demand under explicit Kantorovich bound (verified for declared 0<T<=300 K parameters, all apertures), selected low-temperature fixed-demand ordering.
- Exact homogeneous Maxwell angular spectrum and paraxial error bound; ideal ABCD mode construction (not full cavity Maxwell scattering).
- Fixed-circulation maximum-norm thermal comparison, uniqueness/local stability for existing classical equilibria in the band, a posteriori continuum residual theorem.
- 6912-cell finite-volume equilibrium: existence and uniqueness in 77–80 K band, local fixed-circulation thermal stability, 55-digit interval certificate. Max cell residual <1.382e-15 W; inward margin >1.5048e-14 W; discrete mean 78.07122084–78.07142085 K; incident power 19.9989167–19.9990617 W.
- Frozen-temperature scalar resonant round-trip contraction; NOT proof of joint temperature/cavity dynamical stability.
- Finite-resource, adaptively tuned single-acoustic-phonon Debye-class third-law bound: Q<=const*T^4, T(t)>=T0*exp(-const*t).

## Numerically verified, not globally certified
- 64 geometry/waist designs, selected 24 x 24 x 5 mm, w=7.2 mm, mirror loss 0.003; synthetic isothermal crossing 78.057082 K.
- 55296-cell mean 78.074951 K, span 55.389 mK; separate 6912-cell certificate cannot bound the continuum error.
- Quasistatic lumped 300 to 100 K cooling time 3342.89 s. No transient 3D integration or experimental cooling time.
- 100 K: 206.465 mW optical lift, ~197.062 mW useful capacity, synthetic full-capacity wall COP 0.003583 (40% laser efficiency, 5 W auxiliaries), ~0.7166% of two-bath reversible COP. Actual electrical comparisons unavailable.

## OPEN / blockers
- Cryogenic material-specific spectra, external quantum efficiency and escape kernel, differential background saturation, optical/thermal/damage properties, residual-gas/condensation measurements; literature anchors are separate samples, not a fitted R03 sample.
- Actual vector Maxwell solution for absorbing anisotropic crystal, aperture diffraction, lensing, cavity optics, coupled detuned transient/control stability.
- Continuum existence and rigorous reconstruction/discretization error; global unrestricted geometry/material optimum.
- Hardware construction, calibrated optical/thermal/electrical validation; separate contactless payload coupling; universal efficiency target.
- Adaptive-gap proof is limited to specified finite-resource acoustic regime, not all protocols.

## External execution
R02 GitHub Actions Z3 logs and commit retained. R03 elementary analytic derivations and local numerical/interval calculations executed locally; no new specialist external solver was necessary for these model results, and no new GitHub run is claimed. Deepnote not contacted. No private manuscript/data uploaded. Full vector material-specific solver not run due to missing validated physical inputs and optical boundary configuration. R02 baseline archive manifest retained for provenance. This version does not treat older numerical or conditional statements as experimental closure.
