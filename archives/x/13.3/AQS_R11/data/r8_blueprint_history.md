# R8 certification apparatus — pre-execution design

This is a control/readout architecture, not a fabricated or independently calibrated device.

1. A classical experiment sequencer receives a signed 51-site setting table. Per site it sets the Bloch preparation vector r (norm <=1), through a calibrated basis rotation and a classical Bernoulli mixture of the two eigenstates. In the fixed-setting model the mixture is the preparation density operator; individual random pure-state branches are not counted as fixed pure settings.
2. The analog interaction stage implements the independently specified target H or the device generator L, with a synchronized common evolution clock. Bypass at t=0 establishes the baseline. Multiple short times are scheduled interleaved to detect drift.
3. Local measurement: a calibrated rotation aligns q/|q| to Z. Binary readout is followed by an independent outcome flip with probability (1-|q|)/2, realizing the unsharp POVM (I +/- q·sigma)/2. A zero vector is realized by a fair coin. No entangling readout is required.
4. Store each run's configuration ID, actual time, all 51 bits, calibration version, drift batch, leakage flags and randomization metadata. Aggregate single-site outcomes and centered pair products using the independently specified baseline m_i=q_i·r_i. Do not center on a fitted time-dependent mean.
5. Classical inference: pair derivative matrix -> centered two-site PTM -> subtract pair contributions from single-site tangents -> single-site PTM -> physical GKSL feasibility and incident-norm confidence ledger -> R1–R7 local prediction certificate. Maintain separate residuals for SPAM, time discretization, generator truncation and numerical error.

Physical platforms: Rydberg array (site-addressed rotations, calibrated occupancy/state discriminator, loss flag); trapped ions (site rotations, fluorescence and calibrated crosstalk); superconducting (local microwave rotations, dispersive readout and leakage discriminator). Mixed-state and POVM randomization, timing and independent reference calibrations must be verified on each platform. No circuit dimensions, power or error specifications are asserted without hardware inputs.
