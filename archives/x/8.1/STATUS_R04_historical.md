# QPIC R04 cumulative verification status
Date: 2026-12-01 KST. Full seven-material, finite-resource physical target: **NOT CLOSED**.

## New analytic results
- CLOSED within explicit finite-dimensional single-success-Kraus model: exact brightness/purity frontier and simultaneous two-source overlap optimum. Arbitrary physical filter hardware not certified.
- CLOSED as stated: eigenvector residual/dipole and vacuum rate bound, harmonic spectral perturbation and matched finite Gaussian golden-rule rate bound. Real material residuals, model error and zero-broadening continuum limit not supplied.
- CLOSED as stated: sharp arbitrary-correlation mean-only wafer yield bounds, attained by exchangeable count mixtures; integral minimum-cost routing in the specified capacity graph and port-functional error bound. No physical mask certification.
- Local exact rational regression: 19 input spectra, 737 admissible grid-filter cases; all finite mean/count extremal tests passed. Not an external solver or a replacement for general proofs.

## GitHub external evidence
Public standard ubuntu-24.04 runners, Meep in Debian bookworm. Public generic benchmarks only; private atomic candidate seeds, manuscript, wafer maps and proofs not uploaded. Existing private Dr repo accessible; private Actions free-minute balance not established, so no private runs. No larger/paid runner selected. All workflow commits and blob hashes, actual job IDs and selected numerical log records are in github_evidence_r04.json. Source retrieval script supplied, but this runtime could not fetch raw workflow bytes from raw.githubusercontent.com; GitHub connector had verified the file metadata and contents. The retrieval script itself has not been run successfully here. Full authoritative logs remain on GitHub, not reconstructed.
- 46510554223: 1/3 jobs succeeded; QuTiP numerical integration assertion failed, Meep import dependency failed.
- 46510733654: corrected workflow, 3/3 jobs succeeded. QuTiP 5.2.1 port probability cross-check error 4.4575e-9; PySCF 2.8.0 diamond and cubic SiC PBE host reference; Phonopy 2.38.0 synthetic harmonic test; Meep 1.25.0 actual open 3D ring and bus, two grids. FDTD flux ratio is not modal extraction; strong grid dependence rejects design certification.
- 46510902933: 5/7 jobs succeeded, GaN/AlN/hBN/WSe2/InP; InAs and neutral 15-atom diamond vacancy failed SCF. Coarse GaN and hBN severe grid dependence.
- 46511707278: all four jobs succeeded; InAs finite-smearing SCF, refined GaN and hBN; diamond frozen-phonon curvature via real PBE energy differences and Phonopy. Optical Gamma frequency 53.6086--53.6173 THz in the minimal basis model, not a certified experimental value. InAs fractional occupation does not yield a zero-temperature gap. GaN fine-grid energy and gap differences are small but full convergence not proven. hBN still appreciable grid difference. Diamond vacancy remains unconverged. Quantum ESPRESSO/FEniCSx present in repository suite but not executed in this revision; no GW/BSE or defect electron-phonon calculations.

## Physical obligations remaining (all still open)
1. Actual relaxed and converged defects for all seven material families, charge/spin and excited states, dipoles. Bulk reference cells do not identify emitters. Diamond-vacancy calculation failed and was not the SiV design.
2. Defect phonon/capture kernels, non-Markovian injection and electrical preparation, physically matched coupling. Bulk diamond curvature is only a Gamma-point reference.
3. Actual 3D dispersive ring and bus mesh/PML/time/material convergence, mode normalization and robust optimization. Trial geometry rejected; no physical beta or g certified.
4. Measured or independently validated correlated wafer law and thermal/electrical properties; integrated resource model. Sharp mean-only yield theorem does not calibrate any real wafer.
5. Actual PDK/layout, crossings and control implementation, full application-level quantum channel. Graph routing theorem only.

No universal simultaneous 100% finite-resource result, novelty priority, or experimental validation is asserted. Historical R01--R03 results retained; source and supporting input files cumulative. See manuscript for assumptions and scope.

## Final package verification
- 34 A4 portrait pages; two final pdflatex runs, no overfull boxes or undefined reference warnings detected. All page contact sheets and revised pages 31--32 visually inspected. No separate supplement.
- SHA256SUMS covers delivered files excluding itself. Archive integrity and payload SHA-256 verified.
