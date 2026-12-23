# R02 closure ledger — 2026-11-28 KST
R01 source and model results retained in the cumulative manuscript. R02 is an additional design, not an assertion of revised experimental measurements.

CLOSED within declared models:
- R01 Hamiltonians, QLE, conservation, stability, exact nominal bands, Gaussian fidelity and capacity bounds, ideal limits.
- Exact global external-loading center solution and 10 kHz passive minimax enclosure at fixed internal rates, fixed couplings and aligned detunings. Gap < 7.37e-11 in efficiency. Original fixed-loading coupling-cap minimax.
- New full linearized local-Markov 10 kHz certificate: eta >= 0.99532582 in both directions, output noise <= 0.00023698 forward / 0.00032336 reverse. Full-model global optimum not claimed.
- Passive tolerance box: each detuning +/-100 Hz, each coupling amplitude +/-0.1%, mechanical linewidth +/-10 Hz, fixed electromagnetic linewidths; eta > 0.98567396.
- Passive general-network cut and bandwidth converses, exact-flat finite-dimensional obstruction.
- Finite-energy capacity brackets and achievable rates; reference-channel upper bounds carefully distinguished from actual modeled channel upper bounds.
- Exact ideal 1D electroquasistatic piezoelectric/circuit reduction; nominal AlN reference scales.
- Resonant-pump power formula, scalar thermal invariant interval, isolated-mode nonlinear solution, Duhamel/resolvent/covariance error inequalities.

OPEN / not CLOSED:
- Joint arbitrary-topology, coupling, detuning, losses, and full non-RWA global optimization; fixed finite resources cannot attain unit transfer through a strictly lossy finite cut.
- Exact general nonzero-noise regularized quantum capacity (not inferred from Gaussian input optimization).
- A common normalized 3D Maxwell/piezo/elastic mode in an actual layer stack, cross-mode optical pump coupling, material losses, pump heating, nonequilibrium bath spectra, and package losses.
- Quantitative full-device bounds on residual nonlinear trajectory moments, technical phase noise, and non-Markov reservoir errors. The isolated-mode Kerr result is not a full-converter certificate.
- No physical-device or wall-plug 100% claim. The resonant-pump alternative is not covered by the R02 doubled single-mode certificate.

Verification: both scripts executed successfully; PDF compiled twice; A4 portrait, no overfull/underfull warnings on final build. No external solver used; local exact rational algebra with numerical witness proposal and plots.
