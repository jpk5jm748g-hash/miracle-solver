# NFTR V5 — verification status, 2 December 2026 KST
**Unrestricted atomistic-to-device goal: NOT CLOSED.** Theorems and numerical certificates close the following explicitly identified mathematical problems, not all real-material instances.

## V5 results
- Baseline V4 ZIP: all 56 hashes verified; retained previous proof texts and data; no claim of independently re-proving every historical theorem.
- Fixed local retarded SiC planar model, both polarizations and all frequencies and transverse wavenumbers: enclosure [1293445,1370181] W/m² at 400/300 K and 10 nm. 60,620,800 rectangular cells, explicit evanescent tail <0.00432 W/m², propagating term bounded by [0,992.316] W/m². Fixed material parameters, no material uncertainty or nonlocal correction; exact local electrostatic d→0 scaling proved by dominated convergence.
- Exact finite-coupling scattering Landauer/Caroli formula for central harmonic network with semi-infinite Jacobi reservoirs. Explicit stable three-coordinate counterexample to independent coherent path additivity, exact zero at omega/Omega=sqrt(69/35). Currents computed by ordinary quadrature; errors reported by the quadrature routine are not certified global errors. No generic interacting fermion-boson NESS proof.
- Stable scalar layered half-space susceptibility: exact Schur-complement solution, positive dissipation, frequency-local operator perturbation bound. Actual surface termination and microscopic stiffness not identified. Independent-boson weighted omitted sideband energy <1.833e-28 J per transition for specified S=1 and T=400 K; not full many-body current error.
- Density of stable passive reciprocal rational scattering spectra with full-frequency log budget: same supremum as V4 relaxed useful-band objective at all-forward maximizing voltages. No assertion of finite-order attainment, fixed-load match, actual Maxwell geometric realization or hard stopband. V4's global relaxed enclosure [57148,57425] W/m² applies to this abstract rational supremum. Fixed second-order comparator: [42425,42473] W/m², heat [101115,101214] W/m², efficiency [41.9162%,42.0046%] in stipulated useful-band model. Actual out-of-band heat/auxiliary/material response not determined.
- Arithmetic: local Python + NumPy + SciPy + mpmath.iv. Intervals rely on documented IEEE-754 round-to-nearest and correctly implemented interval/transcendental library; not Lean/Coq certificates. No measurements or claims of independent peer review/novelty.

## External solver
Two actual GitHub Actions runs on public generic SiC benchmark branch, both failed. QE installed, first failed due to exact-match C UPF header check; fixed; second successfully downloaded and hashed UPFs, started PWSCF 6.7MaX, aborted with buffer overflow / SIGABRT, exit 134. No converged SCF or DFPT. Original second artifact recovered and matched SHA256. Workflow and run/commit details in github_solver/EXECUTION.md. Main branch unchanged; no unpublished research uploaded to public repo. Standard runner requested; no paid runner requested; billing not inspected.

## Remaining obligations
1. Actual material-specific bulk and surface electronic/ionic response: independent solver build, converged bulk and surface calculations, damping, validated nonlocal dielectric tensors and uncertainty propagation.
2. Continuous interacting electron-photon-phonon NESS with overlapping reservoirs and conserving approximations beyond the solved quadratic scattering class.
3. Physically realizable fixed-material optical filters, actual 3D nanogap geometry and fabrication/stability, full-spectrum coupled optimization and net system parasitics. Specific feasible design class must be supplied; material-independent universal maximum is not established.
4. Independent replication and experimental validation remain outside the present theoretical computation.

## QA
One cumulative A4 PDF, all historical extension texts retained in its body; 50 pages. PDF compiled twice with no overfull boxes or undefined references in final log. All 50 pages initially rendered; new V5 pages reviewed at contact-sheet scale, final revised tail rendered and checked. ZIP integrity, payload SHA256 and recovered external artifact digest checked. All new code/results included.
