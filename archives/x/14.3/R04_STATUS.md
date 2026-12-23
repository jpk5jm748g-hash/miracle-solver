# R04 verification status — 2026-12-02 (KST)
GLOBAL: OPEN (physical qualification and unrestricted optimization). R01–R03 proofs/data retained, R03 baseline archive and manifest verified before edits.

## CLOSED within the declared model
- Weak continuum existence and uniqueness in [77,80] K for the R03 nonlinear ray/heat equations, at circulation 1715.0733788658429 W and 1550 W. Constructive Neumann lift, clamped Schauder map, Sobolev truncation and nonlocal sign proof. No claim of uniqueness outside this band.
- 45-digit outward interval verification of reference optical heat signs and symmetric Fourier lift bound. T(x) in (77.83,78.31) K a.e., mean in (77.92,78.22) K. This is a genuine continuum envelope, not grid convergence alone.
- Conservative comparison at original circulation against R03 certified 6912-cell root: mean difference <0.152 K, piecewise constant field sup error <0.269 K. Does not prove a mesh convergence rate or 1e-4 K continuum precision.
- 1550-W derated circulation: optimal resonant input <19.620 W throughout 77–80 K; <18.640 W on the continuum enclosure. Fixed coupler c=0.012, residual phase <=1 mrad: steady ideal drive <19.762801 W. Original 1715-W continuum budget remains unverified (bound 20.626 W, not a lower bound).
- Exact sampled feedback recurrence, local coupled thermal cascade stability for finite-volume dynamics, continuum maximum-norm comparison under the necessary regularity. Ideal measured return field, nonclipped actuator, fixed circulation during sample interval; not the unregulated or retarded full-Maxwell system.
- Exact normal-incidence vector slab principal-polarization scattering and Poynting ledger; assumed index and absorption, not real cavity parameters.
- Exact selective radiative-rate threshold for a stationary one-excitation renewal model, including reabsorption/escape and extra heat. Independent numerical test with assumed channels; not a fit of the published 38 K prediction.
- Previous closed R01–R03 theorems retained in their original domains (including fixed-resource third-law bounds).

## Executed numerical benchmarks (not continuum certificates)
- 1550 W 3D rerun: 864, 6912, 55296 cells; refined mean 78.097735 K, minimum resonant input 18.123957 W, max cell residual ~1.01e-15 W.
- 60-digit planar slab power ledger: numerical residual <1e-60, assumed n=1.45/1.47, alpha=1.12 m^-1. Exact algebraic conservation separately proved.
- Two-line synthetic Purcell multiplier threshold ~34.6409014; high-line factor 180 gives expected escaped energy 1.01263066 pump photons' energy per initial excitation.

## OPEN / explicit blockers
- Actual vector nonlinear Maxwell + thermal + cavity solution (finite aperture, anisotropic dispersive tensor, realistic interfaces, all measured boundary conditions). Planar normal incidence is only a benchmark. Actual tensor, spectrum, saturation and escape kernels, optical assembly and thermal/support geometry unavailable.
- Actual delayed and unregulated multimode dynamics; complex-field detector, phase lock, noise, latency, finite actuator bandwidth and damage qualification. Ideal sampled law not a hardware validation.
- Refined continuum error rates and pointwise regularity of the weak equilibrium, actual transient 3D Maxwell/heat calculation, unrestricted geometry/material optimum.
- Specimen-specific cryogenic spectroscopy, vacuum/condensation heat, calibrated calorimetry and electrical measurements, experimental prototype, actual system comparison and global maximum-efficiency claim. Literature 87 K crystal experiment and 38 K published Purcell prediction are distinct. No raw specimen data were supplied. R03 synthetic COP retained; no measured electrical ranking.
- Third-law proof remains restricted to stated fixed-gap and bounded-resource acoustic Debye classes, not arbitrary adaptive protocols.

## Execution and provenance
R04 ran locally: Python 3.13.5, mpmath 1.3.0, NumPy/SciPy solver (versions in prior R03 log and R04 environment output). No new specialist external solver necessary for analytical/ordinary numerical work. R02 GitHub Z3 historical success retained unchanged. No new GitHub execution claimed; Deepnote not used; no manuscript/data uploaded. No full-vector FEM/FDTD execution due to missing actual material/cavity inputs. Archive includes reproducible scripts, raw JSON and logs, R03 historical manifest, new SHA-256 list.
