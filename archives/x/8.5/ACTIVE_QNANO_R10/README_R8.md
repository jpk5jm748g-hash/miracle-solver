# ACTIVE QNANO R8 — slim cumulative package

72-page English manuscript; R1–R7 source and evidence preserved, R8 appended. `architecture_r8.pdf` is a two-page functional/section-interface blueprint (not a fabrication mask). `STATUS.md` explicitly distinguishes proved models, chosen design inputs, and open hardware obligations.

## Reproduce

- Python 3 standard library: `python verify_r8.py > verification_r8.replay.json`, compare numerical results with `verification_r8.json` (Python version field may differ across environments). All mathematical certificates use `Fraction`.
- Previous verifier: `python verify_r7.py`, reads the included `r7_witness.json`.
- Optional blueprint regeneration: `python draw_architecture_r8.py` (ReportLab required). Earlier R7 diagram has its original generator and files.
- LaTeX: `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice or until labels stabilize. Figures already included. `r8_sections.tex` is an exact standalone source excerpt already inlined into manuscript.tex; do not input it twice.
- `sha256sum -c SHA256SUMS` checks original deliverable files. Generated replay files do not overwrite reference records.

No external solver or public upload; no device measurements. All newly calculated numerical design boxes are explicit synthetic examples. The cited dataset is bibliographic, not a downloaded archive. Full device certification is not closed.
