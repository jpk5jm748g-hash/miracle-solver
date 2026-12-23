# Collective Radiation R05 — slim cumulative research archive

Latest English article: `Collective_R05.pdf` (61 A4 pages), with complete `Collective_R05.tex` and all figure dependencies. New geometry blueprint: `r05_blueprint.pdf` (source: `r05_blueprint.py`). R01–R04 calculation artifacts and provenance retained; previous standalone papers omitted. Historical manifests reference their original edition filenames.

Reproduce R05 with Python 3.13 and dependencies in `requirements.txt`:

```
python r05_blueprint.py
python r05_certificate.py
python verify_r05.py
latexmk -pdf -interaction=nonstopmode -halt-on-error Collective_R05.tex
```

The certificate uses exact Fraction arithmetic; the independent NumPy/mpmath diagnostic integrates the incident field only. It is not a full-wave solution of the torus-induced material polarization. See STATUS.md for precise scope and unresolved physical-device obligations. Verify delivered snapshot before regenerating with `sha256sum -c SHA256SUMS.txt`.
