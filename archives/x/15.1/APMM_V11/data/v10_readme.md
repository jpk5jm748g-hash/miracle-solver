# APMM V10 — cumulative molecular manufacturing research and engineering design

**Start:** `APMM_V10.pdf` (cumulative English manuscript), `design/APMM_V10_BLUEPRINT.pdf` (7 engineering concept sheets), `STATUS.md` and `design/V10_DESIGN_SPEC.md`. Prior manuscript source and status are retained in `data/`; the earlier authority PDF is superseded by the current cumulative manuscript. All inherited computational data and source remain.

## Editable design files
`design/trap_sections.dxf`, `design/trap_geometry.scad`, `design/bom.csv`, `design/wiring.csv`, `design/timing.csv`, `design/controller.py`, `design/fast_bias_reference.cir`. CAD and circuit deck are concept inputs, not qualified manufacturing drawings. The SPICE deck was not executed; its simple circuit was solved analytically in the V10 Python reference.

## Replay the new design calculations
From the package root, with Python 3 and dependencies in `requirements_v10.txt`:
```
python code/v10_ring_only.py       # rejected alternative
python code/v10_field.py           # four voxel meshes; stores finest field
python code/v10_system.py          # local Floquet, trajectories, kinetics, budgets
python code/v10_interfaces.py      # independent gate, step and RF transfer
python code/v10_thermal_cavity.py  # thermal/optical/driver budgets
python design/controller.py       # state logic unit assertions
python code/v10_plots.py
python code/v10_drawings.py
python code/v10_blueprint.py
python code/v10_check.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V10.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V10.tex
```
`data/v10_*.json`, `*.npz`, and `*.log` are actual archived outputs. Earlier replay instructions are in the archived per-version READMEs. New computations are local; earlier professional GitHub runs remain in the prior data. No new external execution claimed.

Verify original archive with `sha256sum -c SHA256SUMS` from package root. If replaying calculations, binary/log hashes may change across solver versions. All results are numerical design checks or explicitly defined models, not hardware certification.
