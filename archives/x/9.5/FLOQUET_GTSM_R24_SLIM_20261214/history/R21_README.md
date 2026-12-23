# Floquet GTSM R21 — 3 December 2026 (KST)

Cumulative authority: `main.tex` and `main.pdf` (149 A4 pages). Submission main pp. 1–99; supplement pp. 100–149; R21 new proofs pp. 141–149. The archive stores one authority PDF, full cumulative source, figures, reproducibility scripts, results, and audit logs. Individual reading extracts are distributed separately, not duplicated in the ZIP.

R21 derives the exact all-temperature joint Bohr–momentum Davies matrix and row-overlap bound, Gibbs-weighted exceptional-momentum criterion, exact finite-field momentum multiplicities, a basis-independent worst-state ETH certificate, compact-eigenoperator rigidity and a specified ideal digital exchange circuit. Read `STATUS.txt` for the precise proof scope and unresolved asymptotic statements. `BLUEPRINT_R21.md` and `figures/r21_gate_blueprint.pdf` provide the reproducible gate-level design, not a fabrication or physical power certification.

## Reproduction
From the extracted root:

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
MPLBACKEND=Agg python src/make_blueprint_r21.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r21.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python src/verify_r21_extra.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

Verify the manifest **before** regeneration: PDFs, regenerated JSON and logs can change bytes. The two R21 JSON files contain exact finite-field certificates and floating-point diagnostic data, distinctly identified. Earlier versions' verification scripts and logs are preserved, not all freshly rerun. The original source audit is in `audit_logs/r21_r20_integrity.log`, and final page inspection is recorded in `audit_logs/r21_document_qa.json`. No specialized external solver was needed. No remote action or hardware experiment was executed.
