# R8 certification apparatus — pre-execution design

This is a control/readout architecture, not a fabricated or independently calibrated device.

1. A classical experiment sequencer receives a signed 51-site setting table. Per site it sets the Bloch preparation vector r (norm <=1), through a calibrated basis rotation and a classical Bernoulli mixture of the two eigenstates. In the fixed-setting model the mixture is the preparation density operator; individual random pure-state branches are not counted as fixed pure settings.
2. The analog interaction stage implements the independently specified target H or the device generator L, with a synchronized common evolution clock. Bypass at t=0 establishes the baseline. Multiple short times are scheduled interleaved to detect drift.
3. Local measurement: a calibrated rotation aligns q/|q| to Z. Binary readout is followed by an independent outcome flip with probability (1-|q|)/2, realizing the unsharp POVM (I +/- q·sigma)/2. A zero vector is realized by a fair coin. No entangling readout is required.
4. Store each run's configuration ID, actual time, all 51 bits, calibration version, drift batch, leakage flags and randomization metadata. Aggregate single-site outcomes and centered pair products using the independently specified baseline m_i=q_i·r_i. Do not center on a fitted time-dependent mean.
5. Classical inference: pair derivative matrix -> centered two-site PTM -> subtract pair contributions from single-site tangents -> single-site PTM -> physical GKSL feasibility and incident-norm confidence ledger -> R1–R7 local prediction certificate. Maintain separate residuals for SPAM, time discretization, generator truncation and numerical error.

Physical platforms: Rydberg array (site-addressed rotations, calibrated occupancy/state discriminator, loss flag); trapped ions (site rotations, fluorescence and calibrated crosstalk); superconducting (local microwave rotations, dispersive readout and leakage discriminator). Mixed-state and POVM randomization, timing and independent reference calibrations must be verified on each platform. No circuit dimensions, power or error specifications are asserted without hardware inputs.

## R9 sequencer and reconstruction update (12 December 2026)

Three independently costed operating modes are available: minimum fixed-setting 209 mixed/POVM rows (`data/r9_frame_209.csv`), pairwise 216 rows with verified Neumann inverse bounds, or 495 pure Pauli rows with a much smaller certified pair amplification. For 209 rows: centered pair tangent -> pair particular solution plus seven kernel coefficients per pair -> projected singleton constraints -> joint residual solve -> recovered pairs -> recovered singletons -> physical GKSL feasibility and the existing incident-norm/Lieb--Robinson certificate. The 209 mode is setting-optimal, not necessarily shot-optimal. Use the 495 mode as a stable baseline unless hardware-specific cost/precision warrants another mode. Each setting needs the physical preparation and measurement reference, including axis sign, independently calibrated transverse phase, clock, randomization branch and leakage/drift metadata. The fixed-frame rank theorem assumes those controls are independently anchored. No fabricated device is claimed.

## R10 control-mode update (13 December 2026)
Use the 495-row pure Pauli mode for robust complete-graph recovery (pair amplification 4). The 477-row alternative `data/r10_pure_frame.csv` uses exact trace-preservation erasure recovery (pair amplification 6), with the same 15 local signed preparation/readout symbols in `data/r8_pure_basis_15.csv`. For a known properly four-colorable interaction graph, assign color columns of `data/r10_color_frame_216.csv`; the supplied T3, Mobius and SolidTorus CSVs are explicit finite examples. Unknown or omitted couplings must be separately bounded, not silently discarded. Pair grid -> nine trace constraints -> exact erased-cell recovery -> integer inverse -> singleton subtraction -> GKSL feasibility -> incident-norm certificate. The 209-mode may use sharp arbitrary-axis readout q/||q|| instead of random outcome flips; mixed preparation remains. Its verified joint worst-case bound is too large to recommend as a general noise-robust operating mode. Physical timing and axis/sign labels, preparation/readout calibration, leakage and drift remain independent requirements. No circuit hardware is fabricated or calibrated by this package.

## R11 control and estimator update (14 December 2026 KST)

Use separate, explicitly costed modes; setting count is not a shot, time, or energy metric.

| Mode | Setting table | Required local symbol dictionary | Certified pair-only score factor |
|---|---|---|---:|
| General fixed-setting minimum | r9_frame_209.csv | rational mixed preparation, arbitrary-axis sharp/POVM readout | joint certificate only, very large |
| Reduced complete grid | r11_full_grid_frame.csv (465) | r8_pure_basis_15.csv | 4, exact minimax |
| Reduced row count | r11_pure_frame.csv (453) | r8_pure_basis_15.csv | 6, exact worst pair minimax |
| Noise-optimal independent pairs | r11_robust_frame_18.csv (683) | r11_basis_18.csv | 2, exact minimax |
| Balanced averaged support mode | r11_balanced_frame_51.csv (4096 rows, 4050 distinct) | r11_basis_18.csv | 2, with separate averaged-score error |

Control and data connections:
```
[Independent target H,L and support graph] --------------------------+
[Axis/sign calibration | clock | SPAM | leakage/drift references] ---+---> [certification ledger]
[Mode + frame row + time node + shot allocation] -> [FPGA/sequencer]
 -> [site-selectable +/- Pauli preparation / analog evolution]
 -> [local basis rotation and binary detection + loss flags]
 -> [time-stamped 51-bit record + setting/row ID + calibration ID]
 -> [centered outcome products and finite-difference weights]
 -> [15-symbol grid erasure or 18-symbol dual / balanced marginal]
 -> [coefficient intervals and GKSL feasibility]
 -> [incident norm and local observable error bound] -----------------+
```

In the balanced mode preserve row multiplicities and local symbol probabilities; for each support use the weighted score and the exact dual in `r11_dual18_twice.csv` (divide by 2). Do not pool shots with unknown physical axis/sign labels. For independent 18-symbol pair reconstruction, use trace duals on the spectator side of the observed grid to subtract singleton contributions. In the balanced mode use conditional marginals instead, which cancel higher supports; no recursive subtraction. At fixed uniform tangent error e, degree-50 incident ledger bounds are 15612 e (683 frame) and 14412 e (balanced averaged-score frame); these do not include statistical and calibration costs. For exact sampled endpoint channels and closed dynamics with independently known norm bound J_H, enforce maximum time gap arcsin(epsilon)/J_H for the worst-case observable interpolation radius epsilon in (0,1). This is not a hardware clock specification for the open experimental device.

Rydberg, ion and superconducting adapters retain the previous calibration and loss requirements. No fabricated circuit, measured component tolerance, device resource optimum, or physical accuracy is asserted. The 465-row frame is the new lower-count baseline with the same pair-only factor as 495; the 683-row frame is available when equal-score error reduction justifies the extra settings. Selection of mode requires the actual hardware resource and calibration ledger.
