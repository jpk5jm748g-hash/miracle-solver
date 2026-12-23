# QSI-30 cumulative status — 25 November 2026 (KST)
Author: Han Jae Jun, Chungnam National University.

Input QSI-29 archive: 67ad976ca567e9e192852fa58abcdfe865a1112ebe621d88163c147b5ae5da6e. All 98 manifest payloads checked successfully before edits. QSI-01–29 source sections, code and data retained; previous R29 STATUS preserved as historical. Compiled main/supplement/combined papers replaced by cumulative versions.

## CLOSED in precisely stated domains
- Third-order finite-range integer-energy normal form, operator remainder per spin <= U C4 |lambda|^4, C4=5e82 conservative; arbitrary bounded Hermitian exchange with uniform U, |lambda|<=1. Exact ice compression and winding selection for L>=4. Free-energy density enclosure at every temperature.
- Uniform leading microscopic ground-energy and bare charge coefficients (-4 and 8), with explicit charge-relative inequalities and asymptotic error orders.
- Sequential thermodynamic/weak-coupling cubic energy-density reduction to signed ring interaction. Dressed local limits minimize ring energy density. Does not control fixed-coupling poles.
- Projected scalar/vector Gauss form factors, transverse ring first-moment upper bound and sufficient single-mode criterion (premise not established).
- Exact bare Ising strings, independent harmonic Maxwell static-charge result, specified doubled Z2 seam cohomology, solid-torus exchange phase interference, Gaussian clipping/free-energy bound.

## New regression execution
- certify_core_R30.py: PASS. Exact rational norm majorants, four 64/256-dimensional cycle cases, 16 matrix-exponential remainder tests, compressed resolvent checks; 11,896 Fourier Gauss cases on L=2,3,4 and 396 contractible hexagon vector cancellations. Cycle examples are not full pyrochlore ED.
- certify_geometry_R30.py: PASS. 39 exact bare charge strings, 3 integer Smith matrices, 4 independent Maxwell Green-function grids.
- plot_core_R30.py: PASS.
- tests.py: PASS (existing exact graph, flux, Gaussian-integer, local-spin and perturbative-coefficient tests).
- certify_ground_spectral_R29.py: PASS (6 finite-matrix audits, max Ward residual 4.441e-16).
Other earlier certificates retained, not all rerun this pass. Mathematical proof does not rely on interpreting numerical regression as a thermodynamic proof.

## PDF and source
Main 34 pages, Supplement 30 pages, unified authority PDF 64 A4 portrait pages. Final LaTeX logs have no overfull boxes or unresolved references. All 64 pages checked for A4 and text boundaries; all new and adjoining pages visually rendered and inspected. SHA-256 manifest covers all payloads except manifest itself. Compilation intermediates excluded.

## NOT CLOSED
Fixed nonzero-coupling microscopic Coulomb phase; uniform excitation-scale spectral-projector and dressed-probe transfer; projected ring transverse inelastic lower bound and photon pole/residue/dispersion; dressed electric charge deconfinement and compact dual magnetic monopole; fixed-coupling spectral/phase stability under physical seam, disorder and temperature. Exact blockers are itemized in QSI30_PROOF_LEDGER.md. Energy-density reduction is not a full solution of the quantum spin ice phase problem.
