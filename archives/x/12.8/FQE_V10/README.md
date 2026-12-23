# FQE V10 — cumulative research and verification package

Authority: manuscript.pdf (111 A4 pages), 13 December 2026 KST. The English manuscript contains the V1–V9 sections and V10 extension. Prior scripts, source extensions, figures, raw data, logs and earlier certificates are retained. Prior ZIPs and superseded main PDFs are not duplicated. SHA256SUMS_V9.txt is the historical manifest (not the manifest of the updated files). STATUS.md contains scopes, exact input choices, verification limits, and unresolved obligations. bandwidth_blueprint_v10.pdf is a reduced-mode engineering target, not material CAD.

## Reproduce

```sh
sha256sum -c SHA256SUMS.txt
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verify_v10.py > verification_v10.log
python blueprint_v10.py
latexmk -pdf -interaction=nonstopmode -halt-on-error manuscript.tex
```

Reproduction may change environment metadata and file hashes. Earlier version checks are retained, not rerun by this script. Rational fractions certify the stated mathematical lower bounds; numerical diagnostics are not interval-certified physical device specifications. No external specialist computation, formal verification or experimental data is claimed. Overall physical target remains NOT CLOSED.
