# Collective Radiation R03 — SLIM CUMULATIVE
Latest manuscript: `Collective_R03.pdf` (42 pages, A4), `Collective_R03.tex` (single cumulative LaTeX source). Author/affiliation retained from the previous supplied manuscript.

Build: `latexmk -pdf -interaction=nonstopmode -halt-on-error Collective_R03.tex`.

R03 reproduction from this directory:
```
python slab_certificate.py > r03_slab_intervals.json
python verify_r03.py > r03_run.log
sha256sum -c SHA256SUMS.txt  # verify BEFORE regenerating outputs
```
The first command also creates `r03_cycle_certificate.json`; the second regenerates `r03_verification.json` and two figures. Float results can vary with numerical library versions. Plot PDF metadata may change on regeneration. Exact rational arithmetic needs only the Python standard library. Historical R01/R02 scripts, results and figures are retained for provenance; `R01_SHA256SUMS.txt` and `R02_SHA256SUMS.txt` are historical manifests, not checksums of the current slim archive.

See `STATUS.md` for mathematical scope, benchmark assumptions, execution diagnostics and actual unresolved physical obligations. No new external solver required or claimed. The exact end-to-end probability lower bound applies only to the stated effective model, not an experimentally established device.
