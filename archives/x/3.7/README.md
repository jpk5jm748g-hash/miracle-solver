# NAT R09 cumulative research package
English manuscript `NAT_R09.pdf` and `NAT_R09.tex` (R01--R09). R09 section inserted before original data availability; `r09_sections.tex` retained for audit. Older full PDF/TeX copies are not duplicated in this slim archive; the original R08 ZIP remains unchanged. Historical status, figures, code, raw numerical data, source inputs, and actual retrieved external artifacts preserved. See `STATUS.md` and `github_pec/EXTERNAL_VALIDATION.md` for precise qualifications.

## Reproduction
From this directory, using Python 3.13.5, NumPy 2.3.5 and SciPy 1.17.0 (and Matplotlib):

```sh
OPENBLAS_NUM_THREADS=1 python verify_r09.py
OPENBLAS_NUM_THREADS=1 python electrostatic_r09.py
OPENBLAS_NUM_THREADS=1 python synthesize_r09.py
python blueprint_r09.py
pdflatex -interaction=nonstopmode -halt-on-error NAT_R09.tex
pdflatex -interaction=nonstopmode -halt-on-error NAT_R09.tex
sha256sum -c SHA256SUMS.txt # original archive verification before regeneration
```

Prior version scripts and logs are preserved as research evidence, not rerun in R09. Floating-point outputs can change with libraries and platform. `synthesis_r09.json` supersedes preliminary flux integral in `results_r09.json`. GDS and layout coordinates describe the active-pad fixture only. All model constants and limitations are explicit. The external generic workflow versions are in `github_pec/workflows/`; their Git blob SHAs were verified. Actual raw artifacts and SHA-256 provenance are in `github_pec/` and `github_rlc/`.
