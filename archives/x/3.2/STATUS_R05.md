# QTUR R05 — 2026-12-03 KST

## Baseline and integrity
- Canonical R04 SLIM CUMULATIVE ZIP extracted; SHA-256 23/23 PASS. Individually mounted directory was incomplete and the separately mounted frontier_r04.pdf differed; canonical ZIP used instead. Its verified source, figures, original scripts, result logs, and R01 Deepnote evidence are preserved. Prior status and manifest are retained as STATUS_R04.md and SHA256SUMS_R04.txt (historical, not a manifest of current files).
- All five prior local verification scripts re-executed in a temporary copy, exit codes zero (verify.py, verify_r02.py, verify_r03.py, verify_r04.py, audit_witnesses.py); original evidence files were not overwritten.
- One integrated authority manuscript, R05, no separate supplement. Circuit blueprint is a logical schematic and not fabrication artwork. New illustrative parameters are author-selected, not measurements.

## R05 analytic closure within stated domains
- CLOSED: monitored, number-conserving two-qubit exchange with independent finite-time equal-rate thermal damping and fixed timing overhead. Unique stationary law and explicit mixing bound. Exact energy, entropy, all-lag covariance, finite-N and asymptotic work variance. Physical forward/reverse record KL and data processing; independent-cycle approximation expressly excluded.
- CLOSED: unique global maximum gross power across exchange phases and relaxation durations, and strictly convex fixed-duration optimization. Does not cover excitation-changing controls, coherent unmonitored operation or arbitrary hardware.
- CLOSED: complete-record entropy rate and Fisher information rate for the hot dimensionless inverse temperature parameter. The common measurement channel cannot increase information; incompatible or feedback measurements are not solved.
- CLOSED: sharp supremum of gross work / complete-record entropy over this architecture; Landauer-limited no-operation threshold with separate memory bath, no retained accessible side information, degenerate endpoints, reliable ideal reset. Finite-bath quadratic cost and error-aware lower bound. Threshold is necessary; it does not prove an achievable finite-time net-power maximum.
- Four geometries: Gaussian coarse-graining and Markov additive central limit; clock phase torus (locked orbit); reversal involution; tubular control-neighborhood closure. Stability is proved by minorization, not topology.

## Actual computations
- Local NumPy/SciPy, 300 random parameter sets, 60 timing minimizations, all passed. Largest finite-N variance residual 6.661338147750939e-15; path KL residual 2.220446049250313e-16; finite-difference Fisher information residual 1.4838377748738196e-10. Timing comparison positive improvement 2.7755575615628914e-17 (roundoff). Numerical checks are not interval arithmetic or physical measurements. See results_r05.json for all residuals and versions.
- No external expert solver required for four-state arithmetic and scalar root. No GitHub commit, action or Deepnote run performed in R05. Earlier Deepnote record preserved, not represented as a new execution.

## Remaining/open
- Actual net-power optimum with specified finite-speed low-error eraser, control electronics, memory compression timing, finite bandwidth and work-port efficiency; local hardware error rates, material specifications and thermal conductances absent. Arbitrary non-number-conserving control with incomplete reset and feedback/side-information architecture optimization are open.
- Real-world fabrication, calibration and experiments have not occurred. Publication priority is not established; selected comparison includes Molitor/Landi (2020), Melo et al. (2022), Campisi et al. (2015), Sagawa/Ueda (2009), Bérut et al. (2012), and 2025 control-noise study. No unconditional 100% efficiency or arbitrary-hardware closure claimed.
