# SFQED V12 cumulative package — 2026-12-14 KST

Start with `manuscript.pdf` (93 pages) and `STATUS.md`. The new sections are 61–64; the historical manuscript content, figures, code, numerical outputs and logs are retained. The latest LaTeX source is `manuscript.tex`, with `v12_sections.tex` and `v12_memory_table.tex` plus the inherited figures. `v12_cyclic_blueprint.pdf/png` is a functional model interface, not a fabrication drawing. No full continuum QED or actual device completion claim.

V12 reproduction from this folder (Python, NumPy, SciPy, Matplotlib):
```
sha256sum -c SHA256SUMS.txt
# Reproduction overwrites V12 outputs; run in a copy if preserving the original hashes.
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python quantum_cube_v12.py 2:120 3:60 3:120
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cube_error_v12.py 3:120
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python memory_current_v12.py
OPENBLAS_NUM_THREADS=1 python cyclic_buffer_v12.py
python blueprint_v12.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Exact a priori rational bounds are in `flux_bounds_v12.json`; state-dependent bounds in the same file are numerical evaluations of an exact-arithmetic inequality, not interval-enclosed trajectories. New results in `quantum_cube_v12.json`, `memory_current_v12.json`, `cyclic_buffer_v12.json`. CSV files preserve the sampled trajectories. The original V11 manifest is `SHA256SUMS_v11_original.txt`, and the input verification log is `verify_v11_input_v12.log`. Time-dependent runtime fields and floating-point roundoff may differ between reproductions. No specialist external solver or Deepnote was used. Prior run instructions follow.

---
# Strong-Field QED — Four-Geometry V11 (cumulative)
13 December 2026 KST; attribution inherited from V10.

- `manuscript.tex/pdf`: cumulative English manuscript, 86 A4 pages. Compile twice with pdflatex from this directory. `v11_addendum.tex` is the newly added section source (already embedded in the manuscript).
- `quantum_cube_v11.py/json/log`, `quantum_cube_v11_partial.log`: three completed finite-cube fully quantum diagnostic runs; R=3 interrupted and no result claimed.
- `reproduce_v11.py`, `results_v11.json`, `run_v11.log`, `buffer_trace_v11.csv`: exact rational spectral weights and sampled finite-buffer ledger calculations.
- `blueprint_v11.py`, `v11_buffer_blueprint.pdf/png`: functional energy return architecture; V9 and V10 designs retained, not fabrication-ready.
- Reproduce with `OPENBLAS_NUM_THREADS=1 python quantum_cube_v11.py`, `OPENBLAS_NUM_THREADS=1 python reproduce_v11.py`, `python blueprint_v11.py`. Existing dependencies in requirements.txt. Verification: `sha256sum -c SHA256SUMS.txt` before rerunning, as reproduction may change hashes.
- `STATUS.md` records exact scopes and outstanding issues. Original V10 manifest preserved for provenance. No specialist external solver, experiment or certified quantum interval computation; overall NOT CLOSED.

---
# Strong-Field QED — Four-Geometry V10 (cumulative)
12 December 2026 KST. Author attribution inherited from V9.

- `manuscript.tex` and `manuscript.pdf`: complete cumulative English manuscript, 81 A4 pages. Compile twice using `pdflatex manuscript.tex`.
- `device_gate_v10.tex/pdf`: system verification supplement, 3 pages. Prior V9 blueprint and design spec retained; not fabrication-ready.
- `reproduce_v10.py`, `spatial_v10.py`, `results_v10.json`, `run_v10.log`: exact Fourier Maxwell benchmark, smooth spatial Wilson test and positive spectral check.
- `control_v10.py`, `control_v10.json`, `control_v10.log`: new sampled two-parameter control and modeled energy requirements.
- Reproduce V10 with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python reproduce_v10.py` and `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python control_v10.py`. Dependencies in requirements.txt. `pdflatex device_gate_v10.tex` compiles the supplement. `sha256sum -c SHA256SUMS.txt` checks archive payload; rerunning calculations can change hashes. Original V9 checksum list retained for provenance, not a verification list for modified manuscript/status files.
- `STATUS.md` contains all historical ledgers and exact V10 scope. No external solver or experiment; no certified intervals or actual hardware qualification. Overall status NOT CLOSED.

## Previous V9 README (retained)
# Strong-Field QED — Four-Geometry V9 (cumulative)
Author attribution retained: Han Jae Jun, Chungnam National University.

- `manuscript.pdf` / `.tex`: cumulative English A4 manuscript, 76 pages. Compile `pdflatex manuscript.tex` three times.
- `device_spec_v9.pdf` / `.tex`: 3-page functional system design and verification specification. Not a fabrication drawing or qualified device.
- `v9_blueprint.pdf` / `.png`, `blueprint_v9.py`: editable system architecture.
- `reproduce_v9.py`, `results_v9.json`, `run_v9.log`: positive/negative port work, pulse sweep, volume/twist and spacing studies, phase, exact count distribution, wall sensitivity, Gaussian overlap. `compensate_v9.py`, `compensation_v9.json`, `compensation_v9.log`: nonlinear terminal unstable-mode projection compensation, finite cutoff.
- Reproduce with the ordinary Python dependencies in `requirements.txt`: `python blueprint_v9.py`; `OPENBLAS_NUM_THREADS=1 python reproduce_v9.py > run_v9.log`; `OPENBLAS_NUM_THREADS=1 python compensate_v9.py > compensation_v9.log`; `python plot_v9.py`. Compile the design spec with `pdflatex device_spec_v9.tex` twice. `verify_results.py` checks historical stored V1 diagnostics.
- `STATUS.md` retains historical ledgers and precise V9 scopes. Verify archive with `sha256sum -c SHA256SUMS.txt` (reproduction can change hashes).
- All new numerical values are floating point, not interval-certified; no hardware tests or professional solver runs. Functional design is not fabrication-ready. Full interacting QED4, nonlinear spatial continuum and actual apparatus optimization remain NOT CLOSED.
