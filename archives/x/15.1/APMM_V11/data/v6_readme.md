# Atomically Precise Molecular Manufacturing — V6
Single cumulative authority: `APMM_V6.pdf` and `APMM_V6.tex`.
The older code/data remain intact. See `STATUS.md` for evidence classes and blockers.

## Reproduction
Use inherited `requirements.txt` for local ECG/numerical scripts. Run from this directory:
```
python code/v6_spectral.py
python code/v6_physical.py
python code/v6_jacobi_refine.py
python code/v6_coupled_pulse.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V6.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V6.tex
sha256sum -c SHA256SUMS
```
The propagation scripts take nontrivial CPU time and overwrite their V6 output files. Verify the manifest before rerunning, not after overwriting output logs.
For independent standard reference use `python code/v6_pyscf_smoke.py` in a separate Python 3.11 environment with PySCF 2.8.0, NumPy 1.26.4 and SciPy 1.13.1; the actual GitHub run is recorded in data/v6_github_run1.json. The second run was cancelled after seven verified energy outputs; data/v6_github_run2.json records them. Unfinished calculations are not claimed.

## Scope
Analytic theorems cover exactly their stated domains. Interval and rational scripts are executable certificates with the inherited premises. Finite matrices/grid results are floating-point benchmarks, not physical yield. No lab data, complete-basis proof or physically realized 100% device is claimed.
