# FLOQUET GTSM R23 | cumulative research package
English A4 authority `main.pdf` (165 pages), source `main.tex`, R23 addition `r23_section.tex`. The distribution splits main (pages 1–99), supplement (100–165), and new proof section (158–165). Prior research data and source preserved from verified R22 archive; superseded status/manifests in `history/`. No old ZIP nested. R23-C device blueprint is `device/blueprint_r23.pdf` and editable LaTeX; design JSON, pulse waveform CSV and schedules are under `device/`. These describe effective controls only, not fabrication masks or extracted couplers.

## Reproduce new numerical work
Use ordinary Python with `requirements.txt` (environment versions in results). From package root:
```
OPENBLAS_NUM_THREADS=1 python src/verify_r23.py
OPENBLAS_NUM_THREADS=1 python src/verify_r23_pulse.py
OPENBLAS_NUM_THREADS=1 python src/verify_r23_certificate.py
OPENBLAS_NUM_THREADS=1 python src/verify_r23_theory.py
OPENBLAS_NUM_THREADS=1 python src/export_r23.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=device device/blueprint_r23.tex
```
Read `STATUS.txt` for the exact proof scopes and failed tests. `results/r23_*.json` and `audit_logs/r23_*.log` contain the new finite calculations, including failed first numerical assertions and redesigns. No external specialist solver or remote execution was performed. No experimental data are claimed. The longer-period endpoint compilation has identical ideal terminal propagator, not identical physical noise path or intermediate Floquet dynamics. Higher ladder comparison excludes counter-rotating terms, upward jumps, nonadjacent transition terms and coupler modes.

Run `sha256sum -c SHA256SUMS.txt` to verify the delivered file contents before rerunning scripts, which can update output logs and numerical results. The release archive hash is in the separate SHA-256 file.
