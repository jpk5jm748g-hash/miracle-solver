# QTUR R05 — SLIM CUMULATIVE (2026-12-03 KST)

English integrated research manuscript, LaTeX and compiled A4 PDF. R01–R04 proofs, code, original verification records and figures retained. R05 adds monitored finite-relaxation cycle, exact temporal statistics, timing optimum, information/erasure frontier and circuit blueprint. All results are model-specific where stated; no device fabrication or experimental result.

## Reproduce
1. `sha256sum -c SHA256SUMS.txt` verifies package files before running. SHA256SUMS_R04.txt is a historical manifest and applies to the original R04 ZIP only.
2. Python with NumPy/SciPy/Matplotlib: run `python verify_r05.py`. This writes results_r05.json; versions and seed are in the script/output. For earlier verification run verify.py, verify_r02.py, verify_r03.py, verify_r04.py and audit_witnesses.py in a working copy.
3. Run `python plot_r05_blueprint.py` and `python plot_r05.py` to regenerate new figures if desired. Then `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice (or until references stabilize). Older figures are supplied. Compilation does not need external services.
4. STATUS.md gives exact scope, evidence and open obligations. Historical STATUS and manifests remain for provenance. Only main.pdf is the authority paper. No external solver was used in R05.
