# TOPO-QPIC R8 — verified status (2026-12-03 KST)

**Global research / fabrication closure: NOT CLOSED.**

R7 was preserved as an ideal nonreciprocal gyromagnetic/PEC reference. R8 is a distinct reciprocal SOI synthetic-flux demonstrator, not its physical realization. Opposite circulation, realistic bends, modal transitions and finite-substrate radiation have not been independently solved for the complete chip.

## Executed and verified
- Pre-simulation blueprint and parameter freeze: `blueprint_R8.pdf`, `design_R8.json`.
- GitHub Actions run 47066275098, commit 1c8f982982855843d3b476a944704eb128ef4643: MPB 1.11.1 numerical vector modes at 3 gaps and 3 resolutions, nine runs PASS; NGSpice 42 ideal resistive heater RC benchmark PASS. Raw numerical results and selected log lines preserved. This was a generic component workflow, not the full proprietary chip. No Deepnote or paid runner used.
- Exact finite scattering graph: conservation/passivity and stability proof, 264 internal directed variables per rail; numerical conservation and unitary checks PASS. Mode coupling uses straight-waveguide two-mode approximation, not a certified full-chip Maxwell reduction.
- 9 internal/bus gap combinations, 481 samples each. Final 200/200 nm design: 84.71336064% desired-port power at assumed 2 dB/cm, 99.91728900% at zero loss, 86.21269540% boundary-site intensity; 28.425 GHz sampled half-power span. Not a continuous global optimum, not a measured result.
- Two eigenphase mesh diagnostics: numerical Chern estimate -1; not a certified full-vector Maxwell Chern number. Exact R7 scalar Chern proof is preserved.
- 4 x 128 disorder realizations, two rails and Gaussian spectral quadrature; observed statistics not worst-case certification. One calibrated example improves unconditional worst-state reference fidelity from 0.7366972 to 0.8390074 under the hypothetical heater response.
- GDSII optical-core draft: 192 ring cores, 4 buses, 8 bare terminals, 312 heater markers, 1852 polygons, 1-nm coordinates, record/closure and geometric disjointness checks PASS, minimum inter-object core gap 200 nm. Not foundry DRC/LVS or fabrication release.
- 312-channel ideal DAC/thermal response and schematic netlist generated. 1.0021 W summed ideal source load at selected calibration, 6.7281 W full-scale; actual driver/regulator overhead and temperature distribution unknown. No transistor-level, routed metal or thermal FEM verification. `heater_bank_R8.cir` is an unexecuted aggregate schematic netlist; only the generic single-channel heater netlist was run in NGSpice. Full-bank control computations executed in Python.
- R8 cumulative English manuscript PDF compiled. No new physical measurement or fabrication performed.

## Outstanding pre-fabrication gates
1. Foundry PDK and actual dispersive material/roughness/bend and coupler transition data. Full open 3D vector Maxwell with both circulations, all ports, radiation and absorption; convergence and certified tolerance budget.
2. Actual source/analyzer/gate/detector models, interconnects, tapers, coupling losses, and end-to-end quantum-channel calibration. The circuit is a routing demonstrator, not a fabricated universal quantum computer.
3. Full electronic driver IC/PCB, metal routing, pads/vias and package, foundry DRC/LVS and calibrated thermal FEM including thermal safety and regulator losses.
4. Continuous physical design optimization and independent fabrication/measurement. No 100% delivered efficiency claim.

## Reproduction
See README.md. R7 previous status retained as STATUS_R7.md. All new private design files are archived locally, not uploaded to public GitHub. Prior solver inputs and numerical evidence remain in the cumulative package.
