# Floquet GTSM R20 (2 December 2026, KST)

Cumulative authority: `main.tex` and `main.pdf` (140 A4 pages). Submission main remains pp. 1–99; complete supplement pp. 100–140; R20 new proofs pp. 134–140. The archive stores one authority PDF, full source, figures, all prior reproducibility scripts, results, and audit logs. The separate distribution PDFs are reading extracts, not duplicate files in this ZIP.

R20 directly treats the mixed-field Ising chain with nonzero longitudinal and transverse fields and the same all-site X,Z Davies jumps and exponential KMS rates. It proves canonical weak ETH, uniform thermal fourth moments, a momentum-based zero-frequency weight bound, an unconditional extensive damping theorem for the maximal Bohr gap, and a rank-sensitive spectral certificate. Read `STATUS.txt` for exact hypotheses and the remaining strong-ETH/asymptotic spectral questions.

## Reproduction
From the extracted root:

```
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r20.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The first check must precede execution because regenerating logs, results or the PDF may change their bytes. The R20 script writes `results/verification_r20.json`; `audit_logs/r20_numeric.log` is the actual execution log. The integer resultant is exact and the spin-matrix/time-evolution checks are floating point. Earlier scripts remain in `src/`; their recorded results are retained, not all freshly rerun. No specialized external solver was required and no remote action was executed. R16's imported uniform constant is positive by the cited theorem but has not been numerically evaluated.

`history/R19_*` contains prior status and manifest. `audit_logs/r20_r19_integrity.json` and `audit_logs/r20_document_qa.json` record source preservation and document inspection. Manifest excludes itself and transient TeX build artifacts.
