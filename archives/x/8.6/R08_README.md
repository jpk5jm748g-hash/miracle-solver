# Collective quantum radiation R08 — slim cumulative archive

Read `Collective_R08.pdf` (84 pages) and `STATUS.md`. `Collective_R08.tex` is the full cumulative source, with `r08_extension.tex` separately readable. The prior R07 source edit is preserved as `R07_to_R08.patch`; the original R07 PDF is superseded in this slim archive. The R01–R07 numerical outputs, figures, proof content, scripts and historical manifests/status records are retained. No nested historical ZIPs.

## Reproduction
Before modifying files, run `sha256sum -c SHA256SUMS.txt`. Historical manifests apply to earlier standalone distributions, not to the updated archive.

```sh
python r08_certificate.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python r08_verify.py
python r08_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error Collective_R08.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R08.tex
```

The current certificate uses only Python standard-library rational arithmetic. Independent checks use NumPy/SciPy; figures use Matplotlib. No new external solver was run. `r08_verify.log` includes all frequency-run diagnostics. `r08_certificate.log` contains successful output; STATUS records the two initial failed design assertions and their explicit remedies. The PDF is a cumulative theoretical manuscript, not a physical certification. The 99% probability result is restricted to the explicitly specified zero-delay Markov network and loss budgets. See STATUS for remaining obligations.
