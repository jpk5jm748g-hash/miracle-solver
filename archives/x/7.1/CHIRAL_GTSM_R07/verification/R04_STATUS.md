# CHIRAL–GTSM R04 — cumulative proof/verification ledger (3 December 2026 KST)

## Source integrity and scope
- Full R03 ZIP extracted; 34/34 original manifest entries matched. Historical R01–R03 ledgers, data and original proof sources retained; newest authority PDF only. The loose mounted directory was incomplete, so the ZIP, not the loose files, was used.
- No Deepnote call. Local Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 for ordinary linear algebra, plotting and LP. GitHub used only for PySCF external professional solver. No paid runner requested; billing not independently checked.
- All theorem labels apply to explicit model classes; no universal material-level solution, novelty/priority guarantee or peer review is claimed.

## R04 analytic closures
1. Full Fock lift of elastic S, exact drain excess covariance, Fermi occupation and Pauli blocking: CLOSED for independent quasifree elastic normal reservoirs. Not general interacting transport.
2. Exact finite-temperature weighted spin/charge resource Pareto support and explicit threshold spectrum: CLOSED for the measurable spectral relaxation with the R03 trace budget. Physical rational realizability, useful load, and constrained material optimum remain OPEN. Zero spin for a single drain orbital is exact.
3. Full secular interacting Fermi generator: TR-even stationary state, equal spin-resolved addition/removal, exact spin null, faithful uniqueness with strictly positive complete contacts, charge/energy balance: CLOSED in the explicitly defined Davies class without extra Lamb shift. Arbitrary strong/nonsecular interacting CISS not closed.
4. Mirror-pseudoscalar parity and synthetic-contact resolvent sensitivity: CLOSED in the defined finite-dimensional model. No full relativistic optical spectrum, no measured junction prediction.

## Actual local checks
- Full 64-dimensional elastic Fock matrix, 5 occupation cases: covariance max error 2.22e-16; unitary residual zero reported. Exact full Fock construction, not a one-electron occupancy approximation.
- 20 independent finite-grid linear programs vs analytic relaxed support; max absolute difference 1.6888662801139986e-05, resource error 3.55e-15. Floats are consistency tests, not interval certification.
- Interacting 64-state triangular ring, 42 energy-number groups, 108-dimensional block-secular linear system, 5081 jump terms. Charge flux 0.08694278419722784 into system from L; maximum spin exchange magnitude 3.32e-17; charge balance 3.20e-16, energy balance 2.11e-16; steady residual 2.01e-16, time-reversal density residual 1.38e-16. Entropy production 0.19872636387937725 k_B/model time; min density eig 3.6858e-05. All synthetic parameters, not device measurements. Uniqueness proof separate from numerical solve.
- R03 SOC restriction + R04 sorted SVP frontier energies: 3 contact partitions, 1501 energy points each. Max sampled |P_z| 0.003286964709719664 (1→3), 1.633625337545659e-05 (2→2), 6.515794479209072e-16 (3→1). Contact coupling 0.025 Ha, chosen Hadamard orbitals, not calibrated real contacts. No global continuum maximum asserted. Max symmetry/flux residual 1.43e-15; SOC rounded-matrix projection correction 1.39e-11 Ha. Mirror surrogate constructed by spin conjugation, not independently recalculated mirror SOC. No MP2 correction in the transport Hamiltonian.

## R04 external solver (actual GitHub)
- Public PR 184, only published NIST CHFClBr geometry and generic solver workflows. No manuscript/unpublished proof or surrogate device parameters uploaded; no private repo write or merge requested.
- Run 47006875899 FAILED: PySCF 2.8 TDHF NumPy helper ValueError with NumPy 2.4.6. Run 47007213749 FAILED: TDHF convergence assertion after version pin. Neither produced accepted result JSON. Run 47007558977 SUCCESS: third commit fa4bbb9ebf23a1f49f8e10aa3a71fb2b060909c0, job 143916660140. PySCF 2.8.0, Python 3.11.18, NumPy 1.26.4, SciPy 1.13.1. Scalar X2C-reference DF-MP2 in 83 and 153 AO bases; nonrelativistic dense RHF singlet TDA in 1666-dimensional SVP basis. The TDA method was chosen after TDHF failure, not equivalent to TDHF. The output is finite-basis approximate theory, not exact correlation or measured CD. No two-electron relativistic picture change or optical operator picture change certified.
- Both mirror scalar DF-MP2 total energies equal at printed precision: -3195.967327984172 Ha (SVP), -3197.031764794257 Ha (TZVP). Correlation energies -0.7319550422944298 and -1.0837774673397393 Ha. Basis difference is not an uncertainty bound. 8 TDA excitation energies, max eigensystem residual 2.7879047163015483e-13 Ha, mirror excitation difference zero reported, oscillator strength mirror error 1.3683498778505054e-14, dipole pseudoscalar mirror sum error 7.299716386910404e-15. Pseudoscalar in solver convention; not absolute CD intensity. Complete successful numeric rows transcribed; selected failure and execution receipts retained, full raw GitHub log files not copied. Links may expire according to retention.

## Remaining genuine obligations
- Material-specific spin-dependent many-electron Hamiltonian with controlled basis/correlation, actual surface/electrode geometry and contact self-energy, phonon spectra and derivatives, charge-transfer state. R04 public molecule is a selected benchmark, not user-specified material.
- Interacting nonsecular finite-coupling Fermi transport including physical electron/phonon bath and all relevant coherences; complete weak-coupling result is a null and cannot resolve all CISS observations.
- Joint fixed-resource causal physical spectral synthesis with power delivery and all device energy costs; relaxed Pareto optimum is not the actual device optimum. No actual 100% thermodynamic efficiency established.
- Calibrated relativistic optical response, real CD and spin experiments, discrimination against competing mechanisms. No measurements fabricated.
- Device blueprint is conceptual and names all four mathematical tools; not a mask, tested device or fabrication specification. The synthetic ring, contact parameters and benchmark material were selected for this calculation.

**R04: PARTIALLY CLOSED. Universal microscopic CISS and physical device optimum: NOT CLOSED.**
