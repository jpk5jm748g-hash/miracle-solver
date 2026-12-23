# FQE V3 — final audit | 2026-11-30 KST

**Overall physical objective: NOT CLOSED.** The cumulative manuscript retains the V1 and V2 results and adds the V3 proofs. CLOSED below applies to the stated mathematical models only, not a fabricated or independently validated apparatus.

## V3 mathematical results

1. Detuned, dephased Markovian single-excitation model: exact unconditional collection probability, resonance linewidth optimum for positive electronic decay, and coherent single-rail channel fidelity ceiling. Population efficiency and coherent transfer are distinguished; actual material rates and non-Markovian effects are not derived.
2. Affine forward grating spectrum: exact relativistic recoil defects and free spectral range obstruction at constant transit pulse area. Four hypothetical parameter screens (1 eV photon, 10/100/1000/200000 eV electron); index 1.5, except 1.2 for the 200 keV candidate. Neither actual mode vertices nor a real grating eigenproblem were solved.
3. Surface Maxwell model: exact local dispersive Drude sheet solution, energy normalization and passivity; material and linewidth screening and sharp Gaussian free-drift minimax width in the paraxial model. The illustrative free-electron mass, carrier-density requirements and weak-collision linewidth estimates are model assumptions, not certified material properties. A finite lossy sheet and confinement require a separate electromagnetic and material calculation.
4. Weighted continuum mode tails: norm-resolvent estimate for square-integrable weighted form factors on a fixed semibounded electron Hilbert space and gauge-covariant residuals under unitary representation changes. Not a proof of point-charge relativistic QED or renormalization.
5. FEL: exact self-consistent synchronous trajectory and finite-time growth limit in a single-wave Hamiltonian, exact field/beam/switching energy ledger, finite-time relative linear perturbation bound. The constructed synchronous family approaches full beam extraction only as the required wave number becomes unbounded, not a finite-machine 100% result. An illustrative dimensionless run at phase pi/2 extracts 57.6%; at pi/3 it extracts 44.1415316%, with nonzero switching work. Full multimode Maxwell--beam evolution, space charge, emittance, slippage, radiation, machine wall-plug efficiency and tolerances remain unverified.
6. Metrology: exact loss-aware flagged two-arm QFI and optimum input weight, with independent damage-risk bound. Actual sample response, damage and detector performance remain unverified.

## Execution and evidence

- V1 and V2 source code, datasets, all 32 scalar ladder rational enclosures, and logs preserved from the prior archive (prior manifest verified before extension). These are not new V3 runs. Historical V2 status: `STATUS_V2.md`.
- `verify_v3.py`: executed locally, PASS. Python 3.13.5; NumPy 2.3.5; SciPy 1.17.0; mpmath 1.3.0. 80 detuned/dephased integrated master-equation comparisons and 80 resonant linewidth optimum checks, maximum absolute disagreements 2.220446049250313e-16 each; four grating screens, four sheet screens, two single-wave FEL trajectory comparisons, five metrology amplitude screens. These are floating-point diagnostics, not new rigorous interval enclosures. FEL largest Hamiltonian diagnostic residual 2.1176269626721478e-8 (dimensionless model), not an interval error certificate. The analytic energy identity is separate from this numerical check.
- PDF: 44 A4 portrait pages, 28 sections, 26 references, 4 figures, 11 captioned tables. Built with latexmk/pdfLaTeX; final log checked for warnings; all 44 pages rendered and contact sheets inspected. No visible clipping or overlaps. No separate supplementary manuscript.
- GitHub: designated public solver and private research repository access checked. No commit or workflow was created and no external specialist solver run was claimed. All new calculations were local. No private research was posted publicly. The user requested GitHub for any required subsequent external solver; concrete geometry, material response, beam and boundary inputs are still needed for a meaningful specialized run.

## Unresolved physical certificates

- Simultaneously feasible three-dimensional finite geometry, measured or validated dispersive material and losses, full target/spectator/radiation spectra, electron confinement and overlap, transit/control area, and collection channel.
- Microscopic many-body/reservoir reduction with appropriate UV/IR and gauge treatment, space charge and beam transport; full relativistic QED is not constructed.
- Full Maxwell--electron FEL machine, finite admissible taper and resource/energy budget including drives, controls and cooling. No physical universal 100% optimum is certified.
- Material-specific phase/amplitude transfer, detector response, uncertainty and damage bounds for a real instrument.

No measurements or independent peer review are claimed. Parameter choices are illustrative and documented; failure of the illustrative design screen is not a universal impossibility theorem for other architectures.
