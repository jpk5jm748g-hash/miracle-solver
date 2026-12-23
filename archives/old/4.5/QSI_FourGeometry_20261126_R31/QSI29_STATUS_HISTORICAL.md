# QSI-29 final status — 24 November 2026 (KST)
Author: Han Jae Jun, Chungnam National University.

Input QSI-28 archive SHA-256 verified: a98a57a32c1d0749e4244cb0d4271ed636d345a43496e3fbea45d1a3225c206c. All 92 input payload hashes checked successfully before edits. Prior QSI-28 proof ledger and historical status retained; prior manuscript sections, code and data preserved. Replaced old compiled papers with cumulative R29 versions.

## CLOSED (specified finite microscopic XXZ model)
- Exact pair-product variational witness: for each of six colour matchings on either diamond sublattice, E/Nt=U*y^2-2*jbar*y and d=2*y^2; all L>=2, fixed Hermitian complex bonds, U=Jzz>0, no longitudinal field. The six equal-size partitions exhaust all exchange bonds. This proves e0<=-u(j1), u(j)=j^2/U for j<=U/2 and j-U/4 otherwise.
- Parity bound extended to every state (including mixed states), independent of energy conservation: E/Nt>=U*d/2-8*j2*sqrt(d)>=-32*j2^2/U. Ground energy and charge-density enclosures follow (Main Theorem 17.1). For uniform 0<J/U<=1/2, e0 is between -32J^2/U and -J^2/U; d0 between (8-sqrt(62))^2*(J/U)^2 and (8+sqrt(62))^2*(J/U)^2. Ground odd-charge density r0>=u(j1)^2/(64*j2^2) for nonzero bonds. No optimality claim.
- Positive ground-state site-averaged inelastic longitudinal spin spectral mass: >=u(J)^2/(48J^2) on (0,infinity), >=u(J)^2/(768J^2) on [u(J),96J^2/u(J)], uniform nonzero real exchange. Any ground-space mixture; same normalized average over sublattice Fourier modes. NOT a lower bound on transverse neutron intensity at every momentum.
- Quenched Gaussian j1/j2 finite-sample confidence bounds, using Gaussian concentration and folded-normal mean. Constants for energy and charge use bond averages, not a bounded maximum bond. Geometry: standard T^3, exact Z2 charge parity; extensions to twisted quotient require preserved proper colouring, bipartition and distinct neighbors. No new theorem for arbitrary Mobius or solid-torus boundary.

## Regressions in this execution
- certify_ground_R29.py: PASS (96 pair-product local RDM evaluations, 16 geometry/parameter cases; L=2..5; 6 partitions per case; residual <=1.832e-15). Not full extensive ground-state ED.
- certify_ground_spectral_R29.py: PASS (6 eight-spin induced-subgraph ground-state spectral tests; Ward residual <=4.441e-16). The subgraph uses its actual exchange expectation to test the measure inequality; not an independent full-lattice proof.
- tests.py: PASS (exact ice/ring graph, flux and rational moments).
- certify_star_R21.py: PASS (1625 weighted stars and 3 lattices).
- certify_ward_R23.py: PASS.
- certify_star_exact_R28.py: PASS.
- certify_neutron_R28.py: PASS.
Other prior regression data and scripts preserved, not rerun in this execution.

## Publication and archive checks
Main 30 pages, Supplement 27 pages; combined 57 A4 portrait pages. Final pdfLaTeX passes have no undefined reference/citation or overfull-box warnings. All pages checked for A4 dimensions and text bounds, selected theorem and supplement pages rendered and inspected. SHA-256 manifest covers all archive payloads except manifest itself.

## NOT CLOSED (separate microscopic thermodynamic-limit physics)
- Existence of the deconfined Coulomb phase at fixed nonzero coupling in the original Hamiltonian.
- Momentum-resolved inelastic static lower bound needed by the scalar single-mode gapless-excitation method: m0_inel,av(q)>=c|q| uniformly at small nonzero q, and the separate identification of a transverse physical photon pole/residue/dispersion.
- Isolated electric-charge deconfinement, magnetic dual monopole excitations and string tension. The positive local charge density is a virtual-fluctuation result, not particle propagation.
- General physical Mobius seams/solid-torus boundaries, and material-specific neutron cross-section. Existing four-geometry harmonic and projected ring models remain distinct from the full microscopic model.

QSI-29: CLOSED for stated exact bounds, not a full thermodynamic phase proof.
