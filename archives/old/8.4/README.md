# TOPO-QPIC R8 cumulative research / design package

Main deliverables: `main.pdf`, `main.tex`, `r8_sections.tex`, `blueprint_R8.pdf` (pre-simulation design), `layout_R8.pdf` and `topoqpic_R8_optical_draft.gds` (dimensioned, non-PDK optical layout), `circuit_R8.pdf`, `heater_bank_R8.cir` (ideal aggregate schematic), `heater_pinmap_R8.csv`, `optical_ports_R8.csv`, `results_R8.pdf`, `STATUS.md`.

Reference numerical inputs: `design_R8.json`, `modes_R8.json`; actual external run record: `GITHUB_R8.json`, `GITHUB_R8.log`. MPB and NGSpice reference commands are available in `component_R8.py` and `heater_R8.cir`, plus the committed workflow at https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47066275098.

Local reproduction (Python 3, NumPy, SciPy, matplotlib, Shapely):
```
python draw_R8.py
for g in 0.2 0.3 0.4; do python simulate_R8.py --gap "$g" --screen; done
python select_R8.py
OPENBLAS_NUM_THREADS=1 python periodic_R8.py
OPENBLAS_NUM_THREADS=1 python simulate_R8.py --gap 0.2
python layout_R8.py
OPENBLAS_NUM_THREADS=1 python control_R8.py
OPENBLAS_NUM_THREADS=1 python integrated_R8.py
python plot_R8.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
The screens select on sampled data only. `baseline_R8/` preserves the initial 300-nm candidate rather than discarding an unfavorable result. `simulation_R8.json`, `integrated_R8.json`, `periodic_R8.json`, `control_R8.json`, and `layout_R8.json` document the selected model. No PDK release or global physical closure is claimed. R1–R7 evidence and manuscript sections are retained.

Integrity: `sha256sum -c SHA256SUMS.txt`. See STATUS.md for precise scope, limitations and remaining obligations.
