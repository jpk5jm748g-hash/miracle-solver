# QMOT V10 cumulative research package
**Rigorous Quantum Microwave-to-Optical Transduction** — Han Jae Jun, Chungnam National University. 2026-12-03 KST.

One cumulative English LaTeX manuscript and compiled A4 PDF; V1–V9 proof sections, data, scripts and external execution records retained. V9 input ZIP SHA-256 `6db999cdb65018d8d3b43e6d9bf8ddba682792d31e8ae5270ebe9c2f042297d7`; original manifest checked. V10 adds an engineering candidate with drawing, reduced physics simulations, actual public component benchmarks and an exact fixed-rate tolerance-box theorem. See STATUS.txt and data/channel_certificate_v10.json for the release decision.

## Design and reproducibility
- `figures/device_blueprint_v10.pdf`: 3 A4 sheets; scaled optical/electrode intent, cross-section/functional netlist, cryogenic system.
- `figures/device_layout_v10.dxf`: editable preliminary geometry outlines, units micrometres. NOT a foundry mask, routing, or DRC/LVS pass.
- `data/design_v10.json`: geometry, nominal and sensitivity inputs. Initial gap 0.4 um was drawn before simulation, revised to 0.74 um after scalar arc-coupler screen. Actual doublet needs vector solve and trimming.
- `code/rf_base_v10.cir`, `code/rf_target_v10.cir`: lumped circuit netlists. Exact analytic poles evaluated locally; these specific netlists have not been executed in ngspice. Generic independent ngspice benchmark passed in GitHub.

From package root, using Python and requirements-v10.txt (older scripts retain their previous requirements):
```
python code/design_v10.py
OPENBLAS_NUM_THREADS=1 python code/scalar_gap_v10.py
OPENBLAS_NUM_THREADS=1 python code/fields_v10.py
OPENBLAS_NUM_THREADS=1 python code/device_sim_v10.py
OPENBLAS_NUM_THREADS=1 python code/radiation_scenario_v10.py
OPENBLAS_NUM_THREADS=1 python code/calibrated_target_v10.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The scalar gap screen records the continuous estimate; the final drawing uses the rounded gap in design_v10.json. Local field solvers are reduced finite-volume or scalar linear algebra, not specialized external FEM. The actual GitHub standard-runner workflow `code/github_public_workflow_v10.yml` matches blob SHA `69241787edf34e9a6b552a1af2e106485a5264cc`; successful run 47066719032, commit 57e5798942c2c0dbfe03426ec2226b35ae8927df. `data/github_solver_status_v10.json` and `data/github_solver_log_excerpt_v10.txt` contain actual observed outputs. V9 canceled Meep and first V10 failure preserved. No unpublished research was posted publicly, no Deepnote used. The prior high-performance trial is archived as data/calibrated_target_unloaded_trial_v10.json; superseded by loaded-coupling target.

## Critical distinction
The actual proposed geometry fails the declared high-performance release gate in the optimistic reduced model. The separate high-performance target has a certified RWA rate-box efficiency above 99%, but assumes optical/pump internal Q=3e9, R4=900 K^4/W and a loaded 12-kHz EO coupling that are not established physically. The actual isolated ring Q extraction is a nonconverged few-million screen, not a device result. Positive-temperature general quantum capacity, universal-order Pareto optimum, exact damped multipump optimum, complete device vector fields and fabrication/experiment remain open. Overall NOT CLOSED / NOT TAPE-OUT READY.
