# AQS R7 — cumulative research package
2 December 2026 KST. One latest English A4 manuscript and LaTeX source; R1–R6 calculations, data and verification provenance preserved. Read STATUS.md for all scope limitations.

## R7 replay (no network, no specialist solver)
```
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python code/r7_verify.py
```
The script constructs a 51-site paired-axis table and sign frame, tests integer tangent reconstruction and modular rank, and checks exact derivative bounds. In `data/r7_axis_frame_51.csv`, symbol v=0,...,8 means preparation Pauli index floor(v/3)+1 and readout index (v mod 3)+1, with X,Y,Z indexed 1,2,3. The sign CSV specifies preparation eigenvalues. Cartesian product of the two arrays gives a sufficient deterministic tangent experiment. This is a newly constructed design, not the original authors' missing physical codebook.

The experimental source is Zenodo DOI 10.5281/zenodo.17750419 (CC BY 4.0; original collectors credited). Only derived integer aggregates and prior external-execution evidence are included; no new raw-data acquisition in R7. For earlier replay instructions including Python/QuTiP/MPS and GitHub source verification, see `data/r6_readme_history.md` and `data/r5_readme_history.md`. The R4 and R5 solver logs report earlier executed work, not a new R7 run.

## Compile manuscript
```
pdflatex -interaction=nonstopmode -halt-on-error AQS_R7.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R7.tex
```
Check packaged files with `sha256sum -c SHA256SUMS.txt` before running scripts (re-execution may update output files). ZIP checksum provided separately. No nested ZIP or obsolete manuscript PDF.
