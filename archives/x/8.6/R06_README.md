# Collective quantum radiation R06 — slim cumulative package

Read `Collective_R06.pdf` and `STATUS.md` first. `Collective_R06.tex` is the complete cumulative manuscript; `r06_extension.tex` is the appended research section for inspection. R01–R05 historical status/manifests, numerical programs and original figures are retained. The older R05 standalone PDF and source are superseded by the latest cumulative manuscript, not nested as duplicate files.

Reproduce in a Python environment using `requirements.txt`:
```
python r06_certificate.py
python r06_wave.py
python r06_cycle.py
python r06_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error Collective_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R06.tex
sha256sum -c SHA256SUMS.txt
```
The current manifest authenticates the distributed files (rebuilding the PDF may change its hash). Historical manifests record prior editions, and are not all expected to match superseded files. The discrete solve is not an interval or conforming full-wave certification. Exact continuum inequalities and diagnostic estimates are distinguished in the paper and status. No new external solver execution is asserted.
