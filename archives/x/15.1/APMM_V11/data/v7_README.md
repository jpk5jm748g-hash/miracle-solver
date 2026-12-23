# Atomically Precise Molecular Manufacturing — V7
Single cumulative authority: `APMM_V7.pdf` / `APMM_V7.tex` (English, A4). Earlier code and data are retained; see `STATUS.md` for exact evidence classes and open physical interfaces. V6 manifest, status and README are historical data.

## Reproduction
Verify the archive before re-running calculations (scripts overwrite their own output files).
```
sha256sum -c SHA256SUMS
python code/v7_check.py
python code/v7_spectral.py
python code/v7_joint.py
python code/v7_parent.py
python code/v7_h3_nonbo.py
python code/v7_h3_interval.py
python code/v7_resources.py
python code/v7_geometry.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V7.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V7.tex
```
The local scripts use the inherited pinned `requirements.txt`. The moving-frame parent propagation takes several minutes on the local environment. It performs four finite-space runs, including 99,519 steps at the finest settings, not a continuum molecular simulation. The interval scripts depend on analytic proofs and inherited premises, and use mpmath.iv, not a formally verified arithmetic kernel. Do not infer reproducibility from the saved-output check alone.

The public standard external benchmark can be rerun at commit `1813f47591c1d992931aff11896e0968d9f68838` in `jpk5jm748g-hash/miracle-solver`, run 46585231203. The exact retrieved numeric records and run metadata are in `data/v7_github_response.json`. For a separate local reproduction use `code/v7_pyscf_response.py` under Python 3.11 with PySCF 2.8.0, NumPy 1.26.4 and SciPy 1.13.1. Do not conflate external finite-basis results and this package's research-specific local computations.

No physical manufacturing experiment was performed. All novel device/resource benchmarks are declared assumptions; actual physical 100% efficiency/yield and universal atomically precise manufacture are not certified.
