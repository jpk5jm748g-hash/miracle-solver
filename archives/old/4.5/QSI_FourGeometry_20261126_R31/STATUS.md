# QSI-31 cumulative status — 26 November 2026 (KST)
Author: Han Jae Jun, Chungnam National University.
Input QSI-30 ZIP SHA-256: 995c4369cc397a92d3832738a17f1725c4fb4d48f964bdbc5fbf2131d9dc1026. All 107 payloads in the old manifest verified before modification. Prior sections, code, data and figures retained, except cumulative PDFs/sources and current documentation/manifest are updated. R30 STATUS preserved as historical.

## CLOSED, in precisely stated domains
- Local fourth-order dynamical comparison at finite time and fixed-resolution Gaussian correlations, with the exact QSI-30 normal form; same initial state and conjugated microscopic observables. Volume-uniform, not uniform in the vanishing spectral resolution.
- Positive transverse ring inelastic weight, for positive g, spatially averaged ground-space states, even L>=4 and compatible 0<d|q|<=0.1. Bounds m1>=g d^2|q|^2/144, m3<=300000 g^3 d^2|q|^2, m0_inel>=10^-6 d^2|q|^2.
- First-order two-charge compression norm <=24 J*, pinned first-order energy, explicit elementary hops. Not a full interacting charge band.
- Local Gibbs-state lower bound, local finite-temperature inelastic positivity with bounded incident neighbourhood only, nondegenerate Gaussian event average, same-state finite-time Gaussian and seam perturbation bounds.

## Regression execution in this turn
- certify_interfaces_R31.py: PASS. Three periodic witness/plaquette incidence tests (L=4,6,8), 33 charge segment/hop cases, 1000 form factor samples, 12 local-evolution and 12 Gibbs matrix cases, 9 independent normal-form-cycle comparisons, finite L=2 ring moments. Small-chain and cycle examples are not full pyrochlore exact diagonalizations. The sampled minimal form-factor ratio was 7.101124748789596; the analytic bound is 16/9. The initial naive coordinate lift failed and was corrected by lifting the actual alternating sequence before translating it; the final code and proof use this corrected lift.
- plot_interfaces_R31.py: PASS.
- tests.py: PASS; certify_core_R30.py: PASS; certify_geometry_R30.py: PASS. The remaining older scripts are preserved, not claimed rerun this turn.
- Main 37 pages, Supplement 33 pages; unified authority PDF 70 A4 portrait pages. Page dimensions and extracted text boundaries checked on all pages. New and adjoining pages rendered and inspected; sparse terminal Supplement page eliminated by editing the regression paragraph. Final LaTeX logs have no detected overfull boxes or unresolved references.

## NOT CLOSED
Fixed-coupling microscopic Coulomb phase, excitation-scale spectral/state transfer, ring linear infrared lower bound, photon pole/residue/dispersion, higher-order dressed electric pair deconfinement, compact magnetic dual monopole, and disorder/seam/temperature equilibrium and low-frequency stability. See QSI31_PROOF_LEDGER.md for local missing estimates. No claim of complete resolution.
