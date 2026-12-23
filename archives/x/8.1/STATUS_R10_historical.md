# QPIC R10 cumulative status — 2026-12-13 KST
**Overall seven-family physical wafer QPIC: NOT CLOSED.**

## New theorem-level results (CLOSED in their precisely stated models)
- Exact constant JC two-block revival criterion; parity obstruction for single-pulse exact CZ; constructive near-CZ family.
- Exact two-revival composite controlled auxiliary unitary; orthogonal number pointers and ideal nondemolishing zero-false-positive, unit-sensitivity readout. Requires controlled JC pulse, ideal local auxiliary rotation, and phase correction. Physical hardware remains open.
- Finite-time Markov channel-distance bound for the ideal readout, posterior initial-number accuracy versus actual photon survival; explicit loss-budget linkage. No zero false-positive guarantee under positive loss.
- Exact readiness-weighted scalar-loss binary selector dynamic program, exhaustive 2,900 profile comparisons, exact integer target comparisons, all-size upper bound.
- Sharp all-length minimax uniform two-mode coupler theorem for certified splitting intervals, MZI imbalance and phase-precision constraint. Sampled Meep/MPB ranges are not certified intervals.
- New conceptual R10 schematic (not a production mask) with local priority tree, composite readout and coupling reference.

## Executed checks
- Local simple arithmetic: 49 JC pulses, 127 integer revival parity checks; matrix/phase residual maximum 2.46e-12. Two-revival tests for k=2..30; k=2 total gT=33.24749, auxiliary rotation 1.494421 rad, pointer overlap ~6.88e-17. Exact orthogonality follows from the theorem. Hypothetical equal loss ratios 1e-6 give half-diamond bound 6.64950e-5; posterior initial-number correctness-only joint bound 0.9915457655, not photon delivery.
- Exact uniform four-leaf comb optimal for a=19728125127/20000000000 and tau=0.9999999; computed 10k joint 0.9986456665 versus balanced 0.9976612661. At tau=0.999999 the all-size upper bound gives joint <=0.9899152531; exact integer comparison to 0.99. Only independent fixed-output scalar-loss tree model; no arbitrary photonic network claim.
- Meep/MPB 1.25.0 successful actual 8 vector eigenmode calculations, standard public GitHub runner. At normalized f=1.35, gap .16, resolutions 20/32/40 the two-mode transfer length is 32.01978/33.75459/34.12486. Changing gap .10/.24 gives 16.23159/83.07910 at res32. Observed sample envelope robust length 33.03882 and transfer 0.99750295 in lossless two-mode model, NOT a certified continuum efficiency. 100 random scalar optimizations and 20,000 sampled lengths checked, optimizer difference 1.68e-8.

## External job status at package snapshot
Public standard runners, no paid runner requested, no Deepnote, no private design uploaded. Five workflows and 13 jobs: 2 solver successes, 2 provenance successes, 8 failed spin-sector attempts, 1 final SCF job in progress. Actual run/commit/job links in github_evidence_r10.json.
- PySCF 2.8 API failure; corrected API and 2.10 Gamma multigrid contraction helper errors; pinned numpy 1.26.4/scipy 1.13.1 moved past contraction error, but charged-cell cubic Makov-Payne finalizer failed (rho length 487451, grid length 2211027).
- Final workflow explicitly calls low-level SCF and labels uncorrected periodic-cell energies instead of inappropriate cubic slab postprocessing. Spin 2 succeeded at both 2x2 and 3x3; uncorrected free energies -47.84456847558352 and -111.8023298739345 Ha, spin populations 16/14 and 36/34. Spin 0 remains in progress. SCF convergence is not isolated-cell convergence, and no optical transition claimed. Do not treat pending results as preserved.
- Twelve downloaded GitHub artifact archives SHA-256 verified, contents extracted into github_raw_r10; 90-day retention requested and observed in artifact metadata, expiration dates recorded. Exact five YAML blobs recovered from checkout provenance and matched to remote blob SHA. Original runner install/runtime logs and scripts included; full platform runner logs linked, not completely archived. No old cumulative ZIPs nested. Previous artifact outputs/records retained as in R09.

## Remaining physical obligations (all OPEN)
1. Seven-family actual relaxed, isolated charge/spin-resolved atomic structures and excited-state optical transitions. Larger hBN spin-2 SCF succeeded; isolated-cell and spin-0 comparison not certified.
2. Actual electron-phonon/nonradiative rates, injection, calibrated QND/readout and memory survival. Exact ideal composite instrument only.
3. Full dispersive finite-device Maxwell, physical ring, transition/coupler and phase actuator, continuum error and loss/crosstalk. Invariant vector-mode reference only.
4. Actual joint manufacturing law and thermal/actuator/readout resource inputs; no calibrated wafer process.
5. Qualified foundry PDK, physical macro implementation, production DRC/LVS and end-to-end QPIC quantum-channel verification.

R09 historical status and README preserved. The five physical obligations are not declared complete. No novelty priority or measured performance assertion.
