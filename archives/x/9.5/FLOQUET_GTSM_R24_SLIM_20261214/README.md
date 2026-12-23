# FLOQUET GTSM R24 | cumulative research package
English A4 authority `main.pdf` (173 pages), editable `main.tex`, R24 addition `r24_section.tex`. Distribution: Main 1–99, Supplement 100–173, new proof 166–173. Original R23 source content, data and logs retained. Prior manifests and ledgers in `history/`. No older ZIP nested.

R24-D blueprint `device/blueprint_r24.pdf` (editable LaTeX), pre-simulation design `device/BLUEPRINT_R24.md`, target `design_r24.json`, logical-frame waveform and one-period CSV. The nine effective ports are not extracted device elements. The tested passive circuit candidate is explicitly rejected. See STATUS for precise scope and failures.

## Reproduction
From package root, install `requirements.txt` in an appropriate environment. Run:
```
OPENBLAS_NUM_THREADS=1 python src/verify_r24_device.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_parallel.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_circuit.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_cert.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_tradeoff.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_nojump.py
OPENBLAS_NUM_THREADS=1 python src/verify_r24_theory.py
OPENBLAS_NUM_THREADS=1 python src/export_r24.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
cd device && pdflatex -interaction=nonstopmode -halt-on-error blueprint_r24.tex
```
Before modifying results, run `sha256sum -c SHA256SUMS.txt`. The scripts may overwrite their own output JSON on rerun. All R24 outputs are in `results/r24_*.json` and `audit_logs/r24_*.log`. No remote execution, external specialist solver, EM extraction or experiment. Full higher-level density or efficiency is not inferred from a no-jump branch. The historical R23 and earlier logs are not newly rerun.
