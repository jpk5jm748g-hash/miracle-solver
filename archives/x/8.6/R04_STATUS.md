# Collective radiation R04 — 2026-12-02 KST

**Global physical-device status: NOT CLOSED.** R04 adds eight theorem/proposition statements (43 cumulative). The new proofs and certificates cover separate specified models, not a single integrated device. No actual material-specific ring lifetime, measured efficiency, or universal 100% result is asserted.

## Integrity and scope
- Input: Collective_Radiation_R03_SLIM_CUMULATIVE.zip. All 33 manifest entries verified before edits (34 archive files). Historical R01–R03 manifest and status files retained. Historical manifest paths refer to their respective editions, not to this edition's renamed/omitted standalone files.
- Latest cumulative LaTeX and compiled PDF retain prior proof content, figures and references; standalone prior PDF/source omitted in slim archive. R01–R03 scripts, certificates and numerical results retained. R04 reference list extends to 20 entries.

## R04 completed mathematical results
1. Exact finite-volume Drude–Lorentz current energy ledger and causal positive-real permittivity, including nonzero metal conductivity.
2. Open-domain H(curl) complex-Laplace-frequency existence, explicit bi-Lipschitz geometry pullback stability, full weak residual and bounded-output leakage certificate. Not a uniform real-frequency outgoing estimate.
3. Nominal gold finite film normal-incidence Maxwell solution and rational intervals for R,T,A at three thicknesses; strict absorption proof. Literature fit: Olmon et al., Phys. Rev. B 86, 235147 (2012), DOI 10.1103/PhysRevB.86.235147, E_p=8.45 eV, tau=14±3 fs; nominal 14 fs, E=0.8 eV, rational hbar=0.6582119569 eV fs. Nominal model only, not a rigorous interval for actual material variability.
4. Explicit localized harmonic-oscillator transition charge/current/dipole with continuity and Gaussian form factor; exact alternating on-site phase mask and finite-resource operator error bound. Actual traps, addressed controls and extra channels not certified.
5. Explicit UV spectral tail for homogeneous absorbing local Drude–Lorentz media and Gaussian source, infrared integrability for the stated models, finite array trace-to-operator bound. Not the Green spectrum of an inhomogeneous finite optical ring.
6. Time-dependent single-excitation Markov approximation error over finite windows without finite global first moment; exact Ohmic example where the first moment diverges.
7. Explicit damped auxiliary cavity with finite memory retained; exact matched-mode write–swap–store–swap–read lower bound including unwanted cavity remainder. Separate three-mode effective model with Markov external reservoirs, not an exact all-frequency material reduction.
8. Exact vacuum-preserving phase-covariant logical channel, entanglement and average fidelity, Gaussian phase sensitivity and finite-dimensional generator diamond error bound.

## Numerical and exact checks
- `r04_certificate.py`: standard-library Fraction arithmetic, rational square-root inclusion, Machin pi and Taylor complex exponential enclosure with outward rounding. All three film R,T,A intervals width <1e-25; strict positivity. Initial naive Fraction implementation timed out due to denominator growth; corrected with inclusion-preserving outward rounding, then executed successfully.
- The numerical gold film solve independently matches all exact interval centers within 3e-13; maximum Poynting ledger discrepancy 1.1102230246251565e-16. Tau=11,14,17 fs sensitivity samples are not a continuous uncertainty certificate.
- R04 three-mode parameters in units of g: gamma_b=.001, gamma_d=1e-6, kappa_p=1.999, kappa_i=.001, g_s=100, T_w=T_r=32, T_s=100. Exact rational lower bound 0.9968737093180981507231123214576 > 0.99687. Matched-mode prediction 0.9968893741316935. Fixed-schedule optimal temporal-mode probability 0.9968893741316933 (difference numerical rounding). Corrected-phase pure-loss entanglement fidelity 0.9984440813738585; average qubit fidelity 0.9989627209159057. With independent Gaussian phase std=.5 rad the latter is 0.9598559872536317, population unchanged.
- Independent Gramian/ODE discrepancy 3.507083512488407e-12. These floating-point diagnostics are not interval proofs. The rational cycle certificate is analytic and independent of the floating calculation.
- Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. New calculations are analytic/separated solutions and finite matrices, so no external specialist solver required. No R04 GitHub run/commit, Deepnote run, paid compute or simulated external logs. R01 historical external Deepnote run preserved.
- pdfLaTeX compilation: 53 A4 portrait pages, 43 theorem/lemma/proposition/corollary statements, final log without unresolved reference or overfull warnings, all page contact sheets rendered and inspected. Figure/table captions present. No claim of external peer review.

## Remaining physical obligations (not closed)
- Integrate finite-conductivity toroidal geometry, real-frequency outgoing port and actual emitter overlap into one material-specific Maxwell solve; certify real-frequency limiting absorption, trace/pole errors and fit/geometry tolerance rather than insert Laplace s on imaginary axis.
- Choose real emitter level structure/locations and reservoir environment, derive nonradiative, dephasing and thermal rates; demonstrate actual control bandwidth, frequency selectivity and added scattering. Oscillator model, planar gold film and three-mode cycle are intentionally independent; their parameters cannot be combined as a device claim.
- Derive actual inhomogeneous Green spectral measure and memory kernel over the full band, or controlled dilation approximating the input/output temporal channel; full counter-rotating renormalized QED and arbitrary-excitation Markov control not closed.
- Certify the integrated physical channel using actual rates/noise; experimental validation is absent. Positive loss precludes exact unity in the specified lossy models; universal hardware-level 100% remains NOT CLOSED.
