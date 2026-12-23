# Fermion Sign R17 cumulative research archive
- Authority PDF: preserved 115-page R16 authority + 10-page R17 supplement.
- R17 standalone LaTeX: `source/r17_supplement.tex` (compile with latexmk -pdf).
- `code/verify_r17_github.py`: exact rational finite certificates, Python + SymPy (GitHub pinned 1.13.3).
- `code/r17_github_workflow.yml`: workflow used in private draft PR; original repository path `research/fermion_sign_r17/verify.py`.
- `results/r17_github_run.json`: actual observed run metadata and transcribed stdout; `results/r17_local_exact.json`: independent local rerun.
- `AUDIT_R17.md`, `STATUS.md`: proof scope, open gates and solver provenance. Historical sources and outputs preserved; older authority PDF replaced by cumulative latest, not deleted from the original archive.
- Verify: `sha256sum -c SHA256SUMS.txt`. R17 supplement, historical sources, code, results, figures included. Historical proofs not all independently re-proved; no claim of universal fermionic sign-problem solution.
