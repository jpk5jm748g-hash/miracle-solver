# Atomically Precise Molecular Manufacturing — V9 cumulative

Authority: `APMM_V9.pdf` and `APMM_V9.tex` (73+ A4 pages depending on TeX engine/layout). Earlier version statements are historical. `STATUS.md` is the current ledger. All inherited source/data/figures are preserved; older standalone authority PDF/TeX is superseded by the integrated V9. Previous STATUS, README and SHA256SUMS are in data/.

## Reproduction
From archive root, use Python with NumPy, SciPy, SymPy, mpmath and Matplotlib (versions recorded in `data/v9_environment.txt`; earlier requirements retained). Run:

```
sha256sum -c SHA256SUMS
python code/v9_check.py
python code/v9_h2_mobile.py
python code/v9_contracts.py
```

`v9_check.py` independently verifies archived exact certificates without numerical optimization. `v9_global_ion.py` re-proposes the certificates; the exact check is the authority. `v9_global_ion_initial.py` reproduces the weaker preliminary certificate. Re-running numerical proposal scripts may vary across library versions. `v9_h3_interval.py` is the 40-function attempt that was interrupted; it is **not** a completed calculation. Its partial log is archived; the original V7 24-function interval is the basis of the new channel comparison. `code/v9_contracts.py` evaluates exact rational and outward arithmetic benchmarks. Earlier external solver source and records are inherited; no new external job claimed.

Compile the manuscript twice with `pdflatex -interaction=nonstopmode -halt-on-error APMM_V9.tex`. New results: exact global H2+ lower, exact para-H2 fragment threshold and binding, partial H3+ separation, full-space bounded return pulse, cavity optimum, finite-array imperfect compensation and optimal readout policy. Physical manufacturing remains NOT CLOSED.
