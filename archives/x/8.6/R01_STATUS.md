# R01 verification status — 2026-11-28 KST

**Global status: NOT CLOSED at the universal physical-device level.**

## Proved (within declared domains)
- RWA single-excitation reservoir elimination; sufficient kernel moment bound for finite-time Markov approximation.
- Passive electromagnetic channel Gram positivity; finite-dimensional GKSL model.
- Sharp one-excitation Rayleigh and ideal Dicke photon-flux bounds; excitation conservation and fully inverted initial-slope criterion.
- Largest loss-free invariant subspace, exact finite-time survival optimization and lifetime envelope.
- Strict positivity for distinct finite point electric dipoles in unbounded vacuum; no exact radiative dark state in that domain.
- Even axial free-space ring: common Fourier eigenbasis, factorial upper bound, positive Bessel expansion, exact rational alternating-mode enclosure.
- Gaussian form-factor and position-jitter bounds, periodic translation diagonalization, parity vs genuine twisted bundle distinction.
- Finite-time collection Gramian, exact energy/excitation ledger and branching bound, dephasing extension, contractive perturbation bound.
- Exact two-mode resonant cavity efficiency, optimal linewidth for fixed g and atomic loss, intrinsic-loss extension; reciprocal input-mode optimum.
- Conditional phase-switch and storage/readout architecture and resource constraints.

## Executed verification
- Local Python: `verify.py`, `verification.json`, `ring_spectrum.csv`; 70/90 decimal precision cross-check, Dicke cascade, noncommuting collection Gramian, cavity Lyapunov checks. Residuals are numerical, not interval proofs.
- Local exact arithmetic: `ring_certificate.py`, `ring_rational_intervals.csv`. Certified for alternating modes only, via rational Machin/Bessel/alias-tail arithmetic. Maximum internal relative bracket width < 1.5e-27. Decimal endpoints are rounded outward; the relative-width column describes the internal exact fraction bracket.
- Deepnote: succeeded in live shared AQS project, run `8ea48c54-6543-4d22-92ac-2e1cf8042ad5`. The 70-digit spectrum and cavity formula checks are external; the exact interval calculation is separate local arithmetic. `deepnote_verify.py` SHA-256 matches returned block content hash. Parsed stdout values match a local rerun exactly. Initial attempt on stopped shared project blocked by parallel project quota; no other projects stopped or modified beyond creation of research notebooks.
- PDF: 18 A4 portrait pages, LaTeX compiled three passes; no overfull boxes or final cross-reference warnings; all page thumbnails visually inspected.

## Open / conditional
- Real emitter species, measured/material-specific transitions, full microscopic Hamiltonian validation, reservoir correlation and higher-multipole error budget.
- Full 3D toroidal device Maxwell boundary value problem, field normalization, actual coupling to chosen output channel, intrinsic/dephasing/absorption losses and control feasibility. Free-space ring spectrum is not asserted to survive a material resonator.
- Physical density limit and approximation stability: the fixed-radius N→∞ asymptotic is mathematical only. Extremely small radiative model eigenvalues do not certify actual storage lifetimes.
- Full multiexcitation non-Markovian dynamics and general correlated disorders not solved.
- Universal finite-resource physical 100% efficiency has not been achieved. Exact equality requires specified loss-free channels, invariant subspaces and controls; for finite separated vacuum point dipoles perfect radiative darkness is excluded.
- No experiments or measurements; novelty relative to all literature not established. R01 starts this project's cumulative record (no earlier version provided).

## Assumed design choices
- Identical two-level point electric dipoles, axial polarization, even regular ring, R=0.2 wavelength; vacuum zero-temperature Markov benchmark; no drive during emission.
- g/gamma=1,10,100 illustrative cavity resources, no intrinsic cavity loss in those plots; no specific material or device performance inferred.
- Model benchmark and independent local certificate performed analytically/computationally; external solver used Deepnote only.
