# Collective quantum radiation — cumulative R02, 2026-11-30 KST

Global physical-device status: NOT CLOSED. The model-level proofs below are complete within their precisely specified domains; no measured device performance is claimed.

## R01 retained
All 17 files of the supplied R01 ZIP passed its SHA-256 manifest before editing. The latest cumulative manuscript incorporates the R01 text, figures, exact rational certificates, numerical data and historical Deepnote records. The old standalone PDF and TeX are excluded from the slim ZIP; the R01 status/manifest document the source archive. R01 Deepnote run 8ea48c54-6543-4d22-92ac-2e1cf8042ad5 remains historical, not a new run.

## R02 proven advances
- General joint Gaussian displacement covariance; common translation cancellation and independent residual instantaneous mean rate floor. Exact finite-ring packing limit.
- Translation-covariant Markov dephasing: exact Fourier killed Markov generator, logical vacuum/excitation channel and entanglement fidelity. Exact integrated lifetime under independent site dephasing; uniform nonradiative loss bound.
- Coherent mixing with block diagonal loss: second-order protected-mode leakage and retrieval bounds. Exact constant-resonant-envelope lossy swap time and population, general bounded-strength lower bound on transfer time.
- Exact many-excitation common-channel dark-sector dimensions, vacuum invariance for regulated non-Markov RWA baths, discrete Dicke sector coupling and finite-regulator omitted-mode reduction bound.
- Unique global scalar cavity linewidth optimum with intrinsic loss, detuning and specified pure dephasing. Analytic resonance optimum. No equality of reciprocal write efficiency in dephasing environments inferred.
- Closed 3D PEC annular cavity: scalar radial equation, min-max eigenvalue enclosure, full Maxwell spectral-gap lower bound, quantized field normalization and explicit ideal hydrogenic 1s–2p_z dipole example.
- Separate open 3D PEC coaxial guide: rigorous transverse TE/TM cutoff lower bound, normalized TEM fields, rank-one on-shell dissipative spectral density, sole outgoing port after PEC termination, exact unit Markov infinite-time branching and N-1 invariant radiative dark modes.
- Regulated single-excitation non-Markov RWA dark angular sector: exact dressed eigenstate below sector continuum under stated norm inequality; bound on atomic residue. Bare state need not be stationary.

## Actual checks
- Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 / mpmath 1.3.0, local runtime. Executed `verify_r02.py`; `r02_run.log` and `r02_verification.json` are its recorded outputs. Exact proofs are independent of numerical diagnostics.
- Independent full Liouvillian vs Fourier populations: max entry error 6.6623e-16; detuned cavity integrated probabilities: max discrepancy 1.1103e-16. Kernel dimensions checked in 35 finite sectors. Bessel eigenroot cross-checked at 60-digit working precision; exact analytic eigenvalue and gap bounds in paper, not a 60-digit interval certificate. Rank-one TEM test, finite toy dressed-sector eigenvalue and all four pulse regimes pass.
- R01 rational interval certificate is retained, not expanded to the R02 numerical quantities. R02 did not require an external numerical solver: no new Deepnote or GitHub run, no repository changes or commit SHA claimed. No paid compute used. A real dispersive port model would need material and design inputs before a useful full-wave solver run.
- Compiled latest English manuscript with pdfLaTeX, 31 A4 portrait pages, three final passes, no overfull boxes or unresolved-reference warnings; all page thumbnails inspected. Figure and table captions included.

## Assumed benchmark choices and remaining defects
- Selected dimensionless noise and cavity input rates are not measured parameters; ring R=0.2 lambda from R01. Closed cavity a=w,b=2w,h=w/2; distinct open PEC coax a=0.05 lambda,b=0.10 lambda,R=0.075 lambda; radial dipoles in open coax vs axial dipoles in closed cavity and R01 vacuum. Do not combine rates between these geometries without derivation.
- Infinite-nuclear-mass nonrelativistic hydrogenic example illustrates a microscopic dipole, not a selected operational emitter. Degeneracy, wall-induced atomic changes, dispersive optical material, absorption, roughness and real ports require separate physical modeling.
- PEC idealizes conductors, especially at optical/UV scales. Open ideal coax and closed cavity solutions do not certify a real dispersive toroidal cavity with an integrated output coupler. General electromagnetic Green residuals, actual noise and transition truncation, ultraviolet convergence and continuum all-sector dynamics remain open.
- Lossless unit branching is an infinite-time model probability, not a measured 100% storage–write–switch–read cycle. A finite positive loss or bounded-rate switch can reduce fidelity. Dressed-state norm criterion must be verified for the actual regulated physical coupling. No arbitrary-device universal 100% claim, experimental data or publication priority claim.
