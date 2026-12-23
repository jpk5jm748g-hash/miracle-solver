# Collective quantum radiation R07 — slim cumulative research archive

Read `Collective_R07.pdf` and `STATUS.md`. The latest full cumulative source is `Collective_R07.tex`, with the new section separately readable as `r07_extension.tex`. R01–R06 source proof content, prior status/manifests, all prior numerical programs, original figures, and verification records are retained. The old standalone R06 PDF/source are superseded, not nested. The manifest authenticates distributed bytes, not subsequent rebuilds of the PDF.

## Reproduce R07
```sh
python r07_certificate.py
python r07_verify.py
python r07_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error Collective_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R07.tex
```
Before rebuilding, `sha256sum -c SHA256SUMS.txt` checks the archive. Historical manifests refer to preceding standalone distributions and need not match superseded files. Python dependencies are listed in `requirements.txt`; the new rational certificate requires only the standard library. No new specialist external execution was required.

The principal R07 lower bounds are actual continuum inequalities on the same local-response torus and a specified finite-time Markov cycle, not a certified tight reconstruction of the R06 numerical mesh, not a full broadband reduction, and not measurement. See STATUS for scope and remaining obligations.
