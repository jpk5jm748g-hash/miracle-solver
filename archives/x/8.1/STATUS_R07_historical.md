# QPIC R07 cumulative status — 2026-12-03 KST
**Original seven-material physical device and simultaneous 100% target: NOT CLOSED.**

## New mathematical results
Proven in their explicitly specified models: optimal gated capture window; exact damped resonant SWAP and global stopping time (under/critical/overdamped); necessary and sufficient bounded-rate finite-clock release frontier for a specified intensity; exact Gaussian maximizer; common-mode capture-time independence and deterministic phase-error bound; ideal two-port coupler and exact discrete-bin release frontier; one-dimensional layered thermal stability threshold. No claim of unrestricted physical optimality, novel literature priority or fabricated-device performance. The conceptual optical/vertical/control blueprint and programmable release coupler schematic are included. Actual gate and coupler implementation is unverified.

## Reproduction
Internal Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. 100 trials per family, 1300 discrete recurrence diagnostics; maximum observed difference 1.242710379045775e-10. All tests passed. These are floating-point diagnostics, not global interval certificates. Dimensionless example: capture 0.999079298, swap 0.988303585, release 0.984212008, product 0.971804688, unit conditional mode purity in ideal no-dephasing model. No real material rate used. Fixed-stage optimization, not a global constrained total-clock optimum.

## GitHub
Run 47029631024, commit 13a8efe857946bfb58b09931830c9217b62aaaa0; four jobs observed completed success. Public standard runners, generic reference inputs, no unpublished blueprint or private seed upload. Workflow source matches reported Git blob 90249c8185a87aba7aff677cfc99e9ef01ba6b55. Initial local raw URL retrieval failed DNS; source transcribed and hash verified. Evidence JSON preserves returned numerical records and job IDs, not full raw logs.
- QuTiP 5.2.1: four lossy swap dynamics, observed max error 4.903193476235579e-10.
- PySCF 2.8.0: three charged hBN vacancy constrained SCFs; all converged, spin 16/14. Quadratic interpolant minimum 0.031935569995160035 A, curvature 3.6799997115366523 Ha/A^2. Interpolated point not evaluated. No full relaxation/isolated defect/excited-state certificate.
- Meep 1.25.0: four 3D dipole flux calculations. Guided fractions all in [0,1], but substantial grid and left/right symmetry discrepancies. Ring candidate rejected for high extraction in this reference; not a resolution of prior R06 passivity error. No actual physical efficiency claimed.
- FEniCSx 0.5.2: aligned two-layer analytic conduction reference, 4913 nodes, max observed nodal error 1.149080830487037e-14. No actual stack or boundary feedback certification.

## Remaining physical obligations (all NOT CLOSED)
1. Actual seven-family relaxed charge/spin-resolved structure, excited-state manifold, dipoles and error bounds.
2. Defect-specific phonon, nonradiative and injection parameters and open-system validity, including gated memory decoherence.
3. Dispersive 3D Maxwell extraction, PML/mesh/time convergence, modal calibration and actual switchable coupling waveform / drive limits. Reject current public trial ring; no physical optimum established.
4. Actual wafer joint process statistics, thermal stack, electrical/control power and refrigeration budget.
5. Connected production QPIC GDS, foundry PDK, LVS/DRC, calibrated system quantum channel.
R06 reference GDS retained; no new foundry mask. R07 paper compiled to 56 A4 pages; new pages rendered and inspected, no overfull box warnings on final build. All historical files retained except superseded paper/README/status and transient build outputs.
