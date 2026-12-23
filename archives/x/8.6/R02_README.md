# Collective Quantum Radiation R02 — SLIM CUMULATIVE

Read `Collective_R02.pdf` (31 A4 portrait pages). `Collective_R02.tex` is the full cumulative English source. It contains the R01 theory and new R02 sections. Only the latest compiled manuscript is distributed; the older figure PDFs are required assets, not earlier manuscripts.

## Reproduce
Install the pinned numerical packages in `requirements.txt` in an isolated Python environment, then run from this directory:

```sh
sha256sum -c SHA256SUMS.txt
python verify_r02.py
python ring_certificate.py
# optional historical numerical reproduction:
python verify.py
python deepnote_verify.py
pdflatex -interaction=nonstopmode -halt-on-error Collective_R02.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R02.tex
pdflatex -interaction=nonstopmode -halt-on-error Collective_R02.tex
```

`verify_r02.py` writes `r02_verification.json` and `r02_memory.pdf`; the supplied `r02_run.log` is its actual stdout. Regenerating figures and PDF can change file hashes (timestamps and rendering versions). R01 Deepnote records are preserved as historical evidence; rerunning locally is not a new external run. `R01_SHA256SUMS.txt` describes the original archive (its old PDF/source and original filenames are not included here). See `STATUS.md` for exact model scopes and open physical obligations. No real material measurements or new GitHub run are claimed.
