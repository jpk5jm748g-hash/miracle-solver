# V5 — Cumulative Exact-Local-Proof Ledger

**Date:** 2026-11-24 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Document:** *Nonequilibrium Exciton–Polariton Condensation, Coherence and Winding Stability on Twisted Rings*  
**Deliverables:** cumulative 35-page English A4 PDF, cumulative LaTeX plus exact V5 theorem source, 16 embedded vector figures, executable verification, data and SHA-256 manifest.

## Cumulative status

- **Inherited 1–19:** Original model-restricted results in V1–V4 preserved. Their definitions and caveats are documented in `V4_STATUS_HISTORY.md` and `V3_STATUS_HISTORY.md`. All five inherited Python verification programs were rerun successfully for this release; this is a reproducibility check, not an experimental certification or a fresh ab initio proof of the original device reduction.
- **New 20–25:** Six independently formulated V5 results have complete local proofs in `V5_COLORED_TORUS_EXTENSION.tex`, included without omission in the cumulative main paper, and new independent numerical tests in `verify_colored_t3_v5.py`.

### 20 — Exact non-Markovian phase-gauge theorem: CLOSED in specified model

**Definitions:** real exogenous stationary Gaussian detuning with continuous covariance `K`, independent of the pump/loss bath and the initial system state; scalar coupling to the **total-number U(1) charge generator** (not the assertion that gain/loss conserves number); U(1)-covariant continuum flow or finite-cutoff Lindblad generator.

**Transition:** global phase-gauge conjugation is exact pathwise; stationary Gaussian integral variance is `2 ell(t)`; finite-cutoff sector propagation yields `exp(-q^2 ell(t))`; random-unitary averaging yields CPTP maps. For a U(1)-invariant reference state, first-order regression is multiplied by `exp(-ell(t))` and number-based second-order regression is unchanged. In the V3 nonvanishing, stable initial-data class, the twist winding remains fixed for almost every phase-noise path.

**Limits:** does not represent arbitrary microscopic colored quantum baths, spatially independent noise or non-U(1)-covariant coherent pumping.

### 21 — Exact OU crossover and harmonic coherence revival: CLOSED

For `K(t)=sigma^2 exp(-|t|/tau_c)`, the integral gives `ell(t)=sigma^2[tau_c |t|-tau_c^2(1-exp(-|t|/tau_c))]` exactly. For the valid positive-definite covariance `sigma^2 cos(omega t)`, `ell(t)=sigma^2(1-cos(omega t))/omega^2`, giving precise noise-induced revivals. In the pure dephasing finite-dimensional quantum channel, negative slope of `ell` proves failure of CP-divisibility on the indicated intervals while each time-slice map remains CPTP.

### 22 — Positive T³ Bessel sideband theorem: CLOSED

For three uniform independent phase offsets of a **number-coupled frequency/detuning** modulation, the phase-averaged `g1` multiplier is the product of three `J0(2 z_i sin(Omega_i t/2))`. The weights `w_m=prod_i J_{m_i}(z_i)^2` are nonnegative and sum exactly to one. Selecting the first positive zero of `J0` sets the central **comb coefficient**, not the entire observed carrier-frequency spectral density, to zero. The theorem does not conflate incoherent *pump amplitude* driving with total-number phase modulation. Sideband power preservation concerns the normalized phase-only spectral measure, not total device energy efficiency.

### 23 — Exact correlation-noise inversion and finite-resolution certificate: CLOSED

With a nonvanishing calibrated intrinsic coherence, `ell=-log |g1/g1_0|` and `K=ell''` for positive delay. Its symmetric second difference is exactly the convolution of `K` with a normalized triangular kernel. The Lipschitz bound is `M1 h/3+4 delta/h^2`; the `C^2` bound is `M2 h^2/12+4 delta/h^2`. The balancing half-step `(48 delta/M2)^(1/4)` is valid for a **fixed uniform M2 bound over all candidate step sizes** when it lies strictly between zero and the target delay; a step-dependent local bound must be optimized separately. This is a deterministic, model-explicit measurement error certificate, not a measured experimental error bar.

### 24 — Exact Gaussian filter and controlled OU echo: CLOSED

For bounded sign-controlled number-detuning sensitivity `y`, the exact dephasing exponent is half the `K`-quadratic form, equivalently half a nonnegative spectral filter integral. With midpoint sign reversal, the OU exponent has the closed form and a cubic small-time leading term. Implementing such an optical control is not claimed.

### 25 — Möbius exchange-parity transport: CLOSED in imposed boundary model

If `S^2=I`, then the swap eigenchannels satisfy `Psi_s(x+L)=s Psi_s(x)` and momenta `q_{m,s}=(2pi/L)(m+(1-s)/4)`. Scalar phase and detuning controls preserve these sectors and the winding of a nonvanishing odd-eigenchannel. A seam interferometric sign is meaningful with the prescribed polarization reference transporter; it is not evidence that the physical wafer itself is nonorientable.

## Executed independent checks

The release reran `verify_exact.py`, `verify_extension.py`, `verify_continuum_v3.py`, `verify_gaussian_v4.py`, `verify_t3_dephasing_v4.py`, and the new `verify_colored_t3_v5.py`: **all exited successfully**.

V5 numerical evidence (dimensionless synthetic parameters, IEEE floating arithmetic, not a formal interval proof):

| Cross-check | Maximum absolute error / result |
|---|---:|
| OU formula versus independent numerical covariance integral | 4.44e-16 |
| Harmonic formula versus independent covariance integral | 2.24e-16 |
| Controlled OU echo formula versus independent nested quadrature | 2.78e-17 |
| Three-tone 3D phase quadrature versus Bessel product | 7.36e-18 |
| Single-tone direct phase quadrature versus `J0` | 2.59e-16 |
| Fourier–Bessel sideband expansion | 4.45e-16 |
| Three individual infinite-order Bessel weight sums (truncated at order 15) | 1.0 ± 2.3e-16 |
| First `J0` zero | 2.4048255576957724 |
| Central triple-comb weight at this numerical root | 5.60e-34 |
| Triangular noise-reconstruction identity versus numerical quadrature | 1.19e-14 |
| Certified deterministic inversion error bound | Passed at 80 step sizes |
| Five-level finite-Fock conditional charge-q=1 propagation | 5.80e-16 |
| Finite-Fock charge-q=0 propagation invariance | 0.0 |
| Gaussian characteristic function versus Gauss–Hermite integration | 4.90e-19 |

The negative `-2.35e-15` minimum eigenvalue in a 37-sample harmonic covariance Gram-matrix test is roundoff at the theoretical rank-two positive-semidefinite matrix, **not** a negative physical noise variance.

The inherited V3 directed interval certificate establishes the model's non-Goldstone linear spectral gap `< -1/25` and the separate high-mode Gershgorin condition. Those inherited results have no bearing on physical samples beyond their defined filtered-ring model.

## PDF / source / model interface

- PDF: **35 A4 portrait pages**, 16 vector figures, all LaTeX cross references resolved, no LaTeX overfull-box warnings. Text positions were inspected on selected pages and all tested pages lie within A4 page bounds. Rendered preview checked.
- Main paper includes **all** V1–V5 text; new section source kept separately to make local proofs auditable.
- Exact classic Gaussian/cumulant line shape and Jacobi–Anger identities are not asserted to be historically new mathematical discoveries. The contribution documented here is a specified four-geometry polariton-ring synthesis with its exact domains and independently reproducible examples.
- The microscopic exciton–photon-to-effective-equation reduction remains a specified physical approximation. The V5 number detuning is an exact additional control in the *effective* model and a well-defined Hamiltonian control in the finite-cutoff quantum model. Intrinsic experimental dephasing, noise spectra, finite-temperature disorder and practical control waveforms are not claimed measured.
- **Overall V5:** new statements 20–25 **CLOSED in the exact local models**, cumulative ledger 25, no universal device-specific validation claim.
