# R10 verification — 2026-12-14 KST

## New results
- CLOSED (explicit commuting rank-one class only): sharp reset-block resource law N_t = Theta(max(n/eps, n^2/(t eps^2))) for full intervention access and success >=2/3; constructive sine-state phase registers, nine numerical moment checks. No general rank-dependent or streaming register-size converse is claimed.
- Refined exact rational signed-Dyson enclosure for unchanged R07 full positive waveform class: 0.9392174446321842 <= F* <= 0.960814795230526 (rounded display); gap 0.021597350598341863. 256 area cells, 2080 ordered pair and 45760 ordered triple cells per area. Inherited proof and feasible lower bound; exact optimum remains open.
- CLOSED (mathematical identity): self-adjoint lumped circuit with positive capacitance and cosine potential, finite-isometry dynamical residual Duhamel bound and spectral sinc formula. Numeric evaluation at local levels 3,4,5,6,8 not certified by directed rounding. At 512 dimensions lossless Fe about 0.9973706020, residual probability-bound estimate about 0.00786081; this is diagnostic, not a certified physical lower bound.
- Executed joint finite-level non-RWA + phenomenological Lindblad loss/dephasing on local ladders, 27 and 64 dimensions without reference, 256 and 512 split steps each. 64-dim result 0.9963937559605347. The two step values differ by 1.631e-10, not a rigorous total integrator error. Exact finite-model analytical noise perturbation bound 0.0189 for l=4, at chosen T1/Tphi. No physical bath calibration, no joint infinite-dimensional dissipative enclosure.
- R09 conceptual blueprint and unexecuted linearized SPICE netlist preserved. No new geometry, material stack, calibrated transfer, thermal or wall-energy extraction. No actual hardware measurements.

## Remaining NOT CLOSED
General unknown coherent mixed-rank minimax learning and arbitrary streaming memory law; exact optimum of original waveform; validated numerical enclosure of infinite-dimensional cutoff and joint noise; physical EM layout, materials, manufacturing, initialization, parking, readout, thermal and wall-energy certification. Universal perfect recovery is not asserted. Earlier theorem scopes and historical limitations remain as recorded in the manuscript. New work does not independently certify every earlier proof.

## Reproducibility
Local NumPy/SciPy and integer/Fraction scripts executed. No specialized external solver, GitHub Actions job, repository write, paid compute, or Deepnote run. Prior external records preserved. No additional synthetic observations: cumulative 41,945,500 synthetic observations, no experimental data. See data/r10_provenance.json.
