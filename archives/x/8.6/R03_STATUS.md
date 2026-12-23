# Collective radiation R03 — 2026-12-01 KST

**Global physical-device status: NOT CLOSED.** This cumulative edition resolves precisely specified theoretical and effective-model obligations. The certified >99.06% cycle is not a measured device result or a proof of a localized atomic ring with arbitrary materials.

## R02 integrity and scope
All 22 files listed in the R02 SHA-256 manifest passed verification before edits (23 files total including the manifest). Original R01 and R02 status and manifest files are retained as historical records. Earlier manuscript content is retained in the cumulative R03 LaTeX and PDF; earlier standalone manuscripts are omitted from the slim archive. R01 Deepnote run `8ea48c54-6543-4d22-92ac-2e1cf8042ad5` is historical. No new external compute, paid compute, GitHub commit or solver execution is claimed.

## Newly proved (10 theorem/proposition/corollary statements)
- Positive field-plus-Lorentz-oscillator energy ledger; causal passive dispersive susceptibility.
- Exact three-dimensional annular PEC guide with finite absorbing Lorentz dielectric and vacuum lead: separated TEM Green kernel and positive absorption/port decomposition.
- Full-vector Maxwell residual-to-decay rate and eigenvalue certificate for existing solutions, fixed exact boundary, uniform positive absorption, L2 source and strong residual. Explicit strictly positive absorption floor for finite independent smooth compact profiles.
- Quadratic radiative leakage bound under bounded permittivity and smooth source displacement perturbations, with uniform positive loss; shape/trace perturbations excluded.
- Exact nontrivial TE angular sector of the same material guide: no propagating port, positive absorption with rigorous m-dependent upper bound.
- Full-cycle finite-window singular-value optimum for specified passive Markov schedule; globally optimal resonant bounded-strength two-mode transfer over all admissible controls; unfiltered full-transfer cycle certificate.
- Finite-excitation RWA norm convergence of spectral cutoffs for square-integrable transition form factors, explicit Gaussian vacuum tail. Not point-dipole UV removal, not general absorbing Green-tail or full-QED proof.

## Executed numerical and exact checks
- `slab_certificate.py`: four exact Fraction rectangular intervals for material branching, 23 Taylor terms and rigorous geometric tail; positivity and beta<1 verified. Maximum internal interval width <3.1e-53, decimal export outward-rounded to 45 significant digits. Also exact rational cycle lower certificate >0.9906, value 0.9906042884601178373365228665744. No floating-point arithmetic used in the certificate.
- `verify_r03.py`: independent stable exponential-basis Maxwell solve and numerical integration, TE Neumann roots (numerical, not interval-certified), transfer matrix vs ODE integration and 640 sampled arbitrary complex control sequences; temporal discrete SVD versus Gramian eigenvalue. Numerical checks complement the proofs rather than prove global optimality.
- The derived model benchmark uses a=0.25/k, b=0.5/k, L=1/k, omega_r=1.6 omega0, omega_p=0.8 omega0, nu=0.02 omega0. Unit-normalized transverse TEM and m=4 TE distributed source profiles, equal overall transition scale; d_b=1, no additional intrinsic loss or dephasing, g=1000 d_b, d_b T_w=d_b T_r=16, d_b T_s=100. R03 is a different profile realization from the localized R01/02 rings; no identification is made.
- Bright port branch 0.9971163787694897; rigorous d_d/d_b<5.111e-6; numerical d_d/d_b=1.37741415028e-6; full unfiltered cycle prediction 0.99254359914; exact rational lower bound >0.9906. The filtered maximum assumes discarded unwanted mode, and is not an unrestricted device optimum.
- Local environment: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. Maximum Maxwell energy ledger discrepancy 1.110e-16; maximum ODE transfer probability discrepancy 3.751e-12; temporal map singular-value vs Gramian discrepancy 4.857e-17.
- pdfLaTeX compiled 42 A4 portrait pages; no overfull or unresolved-reference warnings in final log; all page thumbnails rendered and inspected. Figures and tables have captions.

## Remaining actual premeasurement obligations
1. Specify actual material dispersion/absorption (including finite-conductivity walls, local/nonlocal response as applicable), exact 3D port geometry and manufacturing shape tolerances. Certify the real outgoing boundary and computed strong/trace residuals. Existing ideal PEC geometry does not certify an actual optical conductor or curved ring.
2. Specify realizable localized emitter profiles, transition energies, dipole strengths, environment/phonon reservoirs, microscopic nonradiative loss and dephasing. The distributed TEM/TE transition profiles and lossless ancillary degrees of freedom are chosen mathematical inputs, not established physical atoms.
3. Derive/validate physical two-mode control implementation, its bandwidth, selectivity, energy and additional loss; certify the Markov approximation over the full control bandwidth. The spectral cutoff theorem does not establish the Markov reduction in general absorbing reservoirs or arbitrary excitation sectors.
4. Close the material-specific absorbing Green spectral tails and, if requested, a renormalized point/counter-rotating theory. These are not supplied by Gaussian vacuum tail estimates.
5. Integrate the actual device's certified rate, control and noise matrices and compute the end-to-end quantum channel (including coherence and output temporal-mode overlap), rather than substitute this idealized probability. Demonstrate measured performance only with data. Strict material absorption and finite positive losses prohibit exact unity within the specified lossy models.
