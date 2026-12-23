# ACTIVE QNANO R4 — latest cumulative package

- `manuscript.pdf`: English cumulative 47-page authority manuscript.
- `manuscript.tex`, `pareto.pdf`, `pulses.pdf`: full compilable source and figure inputs.
- `verify_r4.py`, `verification_r4.json`, `verification_r4.log`: exact new certificates. Python 3 standard library only; `python verify_r4.py > r4_reproduced.json`.
- R1/R2/R3 sources and JSON/log records retained. `python exact_certificate.py` and `python verify_r3.py` reproduce the corresponding certificates locally; R1 uses requirements.txt. `deepnote_solver.py` records historical unexecuted external verification input; the Deepnote run was refused due to quota.
- `STATUS.md`: current verified scope and open physical obligations. `STATUS_R3.md` and `README_R3.md` preserve historical record.
- Build with `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` three times in this directory. No specialist external solver used for R4 because standard-library exact algebra suffices. No publication to external repositories.
- `SHA256SUMS`: check using `sha256sum -c SHA256SUMS`. The standalone ZIP SHA-256 is delivered alongside the archive.

All results refer to declared models and explicit assumptions. No measured full-chip efficiency, fabricated device, or universal hardware closure is claimed.
