# ACTIVE QNANO R5 — latest cumulative package

- `manuscript.pdf`: English cumulative 54-page manuscript.
- `manuscript.tex`, `pareto.pdf`, `pulses.pdf`: full compilable LaTeX and figure inputs.
- `verify_r5.py`, `verification_r5.json`, `verification_r5.log`: exact new certificates. Standard-library Python 3. Run `python verify_r5.py > r5_reproduced.json` from this directory, then compare the JSON with `verification_r5.json`. The retained `verification_r4.json` is needed for the finite-pulse baseline.
- Earlier R1–R4 verification scripts, JSON/log records and historical status are retained. R1 requires `requirements.txt`; the historical Deepnote input is unexecuted due to its prior quota rejection.
- `STATUS.md`: current closure scope, mathematical proofs, verification and unresolved hardware obligations. No specialist external solver was needed for R5. No external repository publication.
- Build with `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` three times.
- `SHA256SUMS`: check with `sha256sum -c SHA256SUMS`. The archive's SHA-256 is provided separately.

The numeric examples are synthetic mathematical certificates, not material or fabricated-chip results. The physical platform has not been closed. Prior status documents are historical, not claims of new runs.
