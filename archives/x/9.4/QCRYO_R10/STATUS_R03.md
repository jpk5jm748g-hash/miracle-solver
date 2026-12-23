# QCRYO R03 — 2026-11-27 KST

Authority: QCRYO_R03.tex and QCRYO_R03.pdf, cumulative R01/R02/R03, 35 pages A4 portrait. Prior standalone papers removed from this archive, prior calculations and code retained. No independent physical experiment or foundry data performed/obtained.

## New verified scopes
- R02 additive drive-port rate implies 1.59155 ms maximum lifetime at 2*pi*100/s. R03 targets 3 ms and reduces coupling to 2*pi*10/s; same drive pulse requires 10x incident energy. 3 ms is a new design requirement, not a measured value.
- Exact rational primal/dual enclosures of specified 3D electrostatic screen continuum. 10 um grid, 204800 cells; exactly divergence-free integer RT0 flux, admissible Q1 potential, energy fractions in continuum_bounds.json. Even 59.5270232477..63.1742096981 fF, odd 66.5828673370..71.3045437523 fF. No full-wave chip inference.
- Twelve independent notch circuits, exact rational continuous band conductance-rate ceilings 197 down to 70/s, after proposed trim and passive-component tolerances. Cn correlated with notch trim; no full multiplex physical network. Harmonic nominal poles evaluated in float. Dressed quantum decay still open. Lifetime budget 73.5015/s for non-drive/non-Purcell decay conditional on rate handoff.
- Conditional 48-bit Gaussian receiver: 334/s hazard, 0.45 efficiency, 2% sign-bias margin, identical translated templates. Interval-evaluated word-error bound 0.0099995110 with 300.86332 ns, a=0.9797932; 340 ns at full amplitude gives 0.0085110191. Restricted certificate energy optimum bracket [291.83599, 294.78384] ns normalized area, within 1% of witness (85 nodes). Not optimum of Bayes risk or arbitrary waveforms; mpmath interval elementary functions, not a formal proof-assistant certificate.
- Two Duffing qutrits, 40 ns switched exchange, numerical corrected isometry error 1.213e-4, leakage 1.471e-8. Independent 32768-step midpoint product; analytic time discretization bound 3.3732e-7, float eigensolver rounding not interval enclosed. Combined conditional half-diamond estimate 0.00124174. Required 249 MHz excursion incompatible with fixed narrow idle notch band without physical tuning. No calibrated coupler or integrated device claim.
- Coercive lossy Maxwell residual theorem; actual mixed-loss superconducting domain does not necessarily satisfy uniform positive volume conductivity. Nonlinear coupled-stage stability theorem and synthetic example. No actual frequency-uniform full-wave port solve or measured cooling Jacobian.
- 48-cell robust 5% load inflation/5% derating: 17.85453 mW per qubit total controller allowance at 4.2 K before extra costs; 23 mW reference fails, 4.3 mW XY-only transfer passes static model. 48/37/117 are static heat/port capacities only; no 117-bit quantum certificate. Warm 48-cell wall allocation 12.835 kW excludes unknown physical switching and unallocated facility costs.

## NOT CLOSED — precise physical and unrestricted optimization handoffs
1. Actual full-wave superconducting package/combined multiport network, uniform inf-sup or residual certificate, real fabrication tolerance measurements and quantum transition matrix elements.
2. Joint receiver calibration and 3 ms simultaneous lifetime, state-jump budget, bias/noise covariance, nonlinear compression, QND and idle crosstalk; no actual device data supporting the joint witness.
3. Actual tunable coupling and detuning ramps, more than three levels, idle isolation, simultaneous multi-gate error, full-round channel, power and wiring.
4. Full foundry cryogenic PDK or calibrated device model and total processor/clock/DAC/bias/memory telemetry; 4.3 mW XY datum is not whole-controller power.
5. Measured simultaneous temperature-stage cooling map, cross derivatives, cable/anchor/calorimetry, and facility wall power. Unrestricted global optimality is unidentified without the actual admissible design class and device functions.
6. Independent integrated experiment. Universal 100% resolution and physical maximum efficiency NOT CLOSED.

## Verification
R02 archive manifest checked before extension. All seven R03 computation/figure scripts executed. Rational/interval assertions passed. LaTeX compiled twice; no overfull boxes or undefined references. All 35 A4 pages rendered and montage-inspected. SHA256SUMS.txt covers archive contents except itself; ZIP CRC test performed. Old PDF/TeX authority removed from archive. Exact rational/interval model certificates, numerical approximations, literature values and design assumptions are distinguished throughout.
