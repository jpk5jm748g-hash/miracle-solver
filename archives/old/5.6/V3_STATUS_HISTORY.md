# STATUS / LOCAL PROOF LEDGER — V3 CUMULATIVE

**Date:** 2026-11-22 (KST)
**Author:** Han Jae Jun — Chungnam National University
**Manuscript:** Nonequilibrium Exciton–Polariton Condensation, Coherence and Winding Stability on Twisted Rings

## CLOSED — mathematical statements within specified models

### V1 retained (7 results)
1. Exact homogeneous reservoir threshold, stationary density branch, global attraction of all strictly positive homogeneous initial states.
2. Necessary/sufficient per-Fourier-mode longitudinal linear stability boundary and all-mode winding inequality in the scalar reservoir model.
3. Polarization-exchange integer/half-integer phase sectors, in an invariant scalar channel.
4. Gaussian ring phase-only exact first-order coherence and fixed-amplitude g2(0)=1.
5. Exactly specified saturable single-mode Lindblad birth–death stationary distribution and g2 correlations.
6. Weak quasiperiodic T^3 drive of the homogeneous density–reservoir: attracting graph and first-order response, with remainder.
7. Locking branch and local stability for a specified dissipative two-mode system.

### V2 retained (4 results)
8. Unique positive minimizer of q_crit(k) for a,b>0, reducing infinitely many mode thresholds to at most two nearby j indices.
9. Complete longitudinal/transverse *linear* Fourier stability criterion in isotropic spinor model with Markovian polarization-selective loss eta>0.
10. Nonlinear orbital attraction modulo phase in each fixed finite Fourier–Galerkin projection; selected component winding is locally conserved.
11. Full complex-spectrum algebraic reconstruction of R, gamma_R, g and g_R from two wave-number sectors with independently calibrated D, gamma, rho0.

### V3 newly proved (3 results)
12. Momentum-filtered loss: finite-band completely positive trace-preserving Lindblad dissipator with jump coefficients sqrt(2 kappa_f) (p-q_star) a_{p,sigma}, producing exactly -kappa_f(p-q_star)^2 in the field first-moment equation. The continuum mean-field equation is a separately specified projected closure; this is not a claim of exact generic semiconductor reduction.
13. Strict **infinite-Fourier-mode**, full-spinor spectral bound for the explicit V3 model with exact rational parameter set (D=1/2,g=R=gamma=gamma_R=1,gR=9/20,P=12/5,L=16,kappa_f=1/10,eta=2/5,s=-1,q_star=15pi/16). All non-Goldstone exponents satisfy **Re lambda < -1/25**. Low |j|=1..13: interval Routh-Hurwitz applied to a real degree-6 conjugate-pair characteristic polynomial shifted by 1/25; rational Machin enclosure certifies pi. High |j|>=14: weighted Gershgorin margin **59003/1200000 > 1/25**. Homogeneous density/reservoir eigenvalues -1,-7/5; transverse Re lambda <= -1/5. The same high-mode weighted row bound supplies a uniform decay semigroup estimate.
14. **Infinite-dimensional continuum local nonlinear orbital attraction** in H^s twisted spinors times H^s real-periodic reservoir for every s>1/2, for the defined V3 model. Sectorial linear operator + 1D H^s Banach algebra nonlinear reaction + rank-one U(1) spectral projection + uniform linear gap + Duhamel bootstrap yields an exponential orbit estimate at rate e^{-t/50} for sufficiently small H^s initial distance. Nonvanishing selected polarization component and half-integer winding 7.5 are preserved. This theorem is *not* restricted to a finite Galerkin projection.

## Computer-verifiable proof certificates
- `verify_continuum_v3.py`: directed 75-digit interval arithmetic, rigorous pi enclosure by rational alternating Machin series, 13 Routh first-column interval arrays, high-k exact rational Gershgorin tail. Re-run: **PASS**.
- `results/continuum_interval_certificate.json`: intervals and exact high-mode rational arithmetic used to substantiate Item 13; no finite spectral scan is substituted for the all-mode proof.
- Original `verify_exact.py`: algebraic checks and legacy high-precision spot checks **PASS**.
- `verify_extension.py`: symbolic V2 minimization and inversion, spectral spot checks **PASS**.

## Computational dynamics (checks only; not proof substitutes)
- The unfiltered q=7.5 spinor has a numerical growth exponent +0.00178709495 at mode j=8.
- The momentum-filtered q=7.5 spinor has numerical maximal longitudinal growth exponent -0.18372434188 (tested j=1..40); the *all-mode* statement is furnished by the independent analytic/interval proof.
- Complete nonlinear spinor-reservoir integration (DOP853; kappa_f=0.1, eta=0.4), grids N=48 and N=64, 126 samples through t=50. N=64 final RMS: longitudinal 9.19758915e-7; transverse 1.17396414e-7; reservoir 1.15567988e-7. Smallest sampled selected-channel density 1.39114394.
- Maximum trace relative difference N=48 versus N=64 is 2.9892e-8 with the code's explicit denominator convention. No rigorous PDE discretization error inferred from this number.
- Existing seven V1 figures and V2 spinor figure preserved; two V3 vector figures added. Ten total vector figures.

## Strictly bounded physical interfaces
1. The theorem concerns an engineered, **momentum-offset** nonnegative Lindblad loss combined with a deterministic coarse-grained reservoir closure. The filter's nonnegative jump rates are model-specified, not measured semiconductor constants.
2. The V3 infinite-dimensional orbital theorem does **not** prove unfiltered reservoir-only continuum nonlinear stability. It does not cover arbitrary nonuniform pumping, generic spin-anisotropic/TE-TM terms, bath memory, strong stochastic noise, or large-amplitude phase-slip nucleation.
3. Quantum photon counting and Gaussian phase-only statistics remain distinct model sectors; V3 deterministic nonlinear attraction does not automatically identify their full counting statistics or phase-slip rates.
4. Finite numerical collocation is independent supporting evidence; the mathematics of Item 13 uses all-mode interval+analytic bounds, not finite-grid numerical stability.
5. No device-specific material measurement, measured loss profile, realized polarization swap, or experimental confirmation is supplied.

**Overall:** V1+V2+V3 local statements 1–14 CLOSED as defined; continuum orbital stability CLOSED for the explicitly engineered V3 PDE and its specified near-orbit class, not for all physical polariton models.
