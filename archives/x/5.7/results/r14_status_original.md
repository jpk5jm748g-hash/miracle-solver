# R14 cumulative validation ledger — 2 December 2026 (KST)
Han Jae Jun | Chungnam National University

## Provenance
R13 source SHA-256 0b759b91ca46f94ace4fc9f36b8b0784b390d41ecbabd9114e310dbaf6004256. Verified all 191 payload hashes. R13 ledger and manifest retained in results. Historical source programs and data preserved; historical scripts not all rerun. Seven new executable scripts actually run: verify_r14_bulk.py, verify_r14_transport.py, optimize_r14_control.py, polish_r14_control.py, replay_r14_control.py, certify_r14_control.py, certify_r14_optics.py. No new external solver or GitHub action required; Deepnote not used. R12 public-data extraction records preserved; no new raw data download.

## New results and exact scopes
* Full homogeneous finite cubic Hubbard–Holstein model: exact defect-layer tridiagonal comparison with all hopping processes and untruncated local oscillators. 36 parameter combinations via integer Sylvester bisection; 256 ring occupation configurations verify count implementation. For V=64,U=128; V=216,U=192; V=512,U=384, certified positive charge-gap lower bounds approximately 40.611373, 13.255951, 179.730773 respectively (t_h=Omega energy=1, g=.01). Exact rationals in JSON. Fixed-U thermodynamic limit not proved; negative lower bounds inconclusive.
* Open-box stationary dipole sum rule for signed measure, and passive optical mass <=2t_h with explicit second moment bound under uniformly bounded local mean phonon number. Passive measures are tight on the closed half-line including possible zero atom. Exact 64-dimensional CAR checks and separate numerical spectrum checks pass. Actual pumped state not known passive. Causal polynomial response converges distributionally along locally convergent sequences to which R7 applies; no pointwise regular dc or order-of-limits claim.
* R14 240-segment field witness: exact integer 100-bit Taylor propagation, 2400 steps, degree 34. Final state error <=3.358e-11, target D error <=4.676e-10, kinetic excess <=.018980000620; independent work residual magnitude <=1.129e-12 (numerical). Both optimization stages reached iteration limit, then feasibility correction and independent certification passed. Global cost interval [.1122,1.39172872874933], improved by about 1.925% on upper side. Lower bound strengthens angle proof using previously certified R13 speed/fidelity bounds (not rerun). No global optimum.
* All 26 selected-sign R13 slab inversion roots certified by integer outward complex rectangle arithmetic and Banach contraction. Nominal radius 1e-6, maximum contraction <=6.256e-6. With target complex modulus perturbation <=1e-5, radius .01, max contraction <=.062741. All denominators nonzero and disks passive. The fixed 25 nm isotropic fused-silica proxy and fitted baseline are retained; not global uniqueness, true substrate calibration, physical error bars or dc. No new experimental measurements.

## OPEN original research goals
1. Fixed nonzero hopping and fixed U homogeneous 3D full charge gap uniformly in V. New finite-volume comparison still leaves extensive cancellation unresolved.
2. Actual Gaussian-prepared bulk stationary regular dc positivity and necessary spectral/limit properties. Passive compactness and distributional convergence do not supply it.
3. Exact global control optimum, full Maxwell incident-field optimum. Nondegenerate bracket remains.
4. Actual material calibrated model identification, intrinsic broadband optical response, low-frequency measurement and predictive recovery/error bars. Local nominal inverse root certificate is not a calibrated experiment.

## Production
Latest single cumulative A4 manuscript and all historical codes/results; no duplicate old manuscript PDF. New compile and page verification recorded below.
83 A4 pages; final LaTeX compile succeeded without overfull or unresolved reference warnings. Every page rasterized and checked for text block excursions outside page boundaries; contact sheet of revised pages visually checked. ZIP manifest and integrity verified by the packaging command.
