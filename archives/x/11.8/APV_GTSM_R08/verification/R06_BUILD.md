# R06 build and verification

- Original R05 manifest checked directly against original ZIP bytes; see R06_INPUT_CHECK.md.
- `python code/r06_local.py`: PASS, floating model checks and exact rational calibration/inertia checks, log retained.
- `python code/r06_ring_certificate.py`: PASS, six exact rational global brackets, log retained. `python code/r06_ring_certificate.py --verify`: PASS, 1,886 leaf intervals and six feasible vectors independently verified using exact integer/rational arithmetic.
- `python code/r06_blueprint.py`: PASS, vector PDF generated and visually inspected as embedded in manuscript.
- `python -m py_compile code/cs_dirac_active_ci.py`: PASS for source syntax only. Exact public source/workflow Git blob hashes verified. External job numerical outcomes not available at archival observation.
- `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R06.tex` twice: PASS, 41 A4 pages, no undefined references or overfull-box warnings in final log. Rendered new blueprint and ledger pages with Poppler. No new external or empirical result inferred from successful build.
