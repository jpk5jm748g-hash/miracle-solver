# Fermion sign problem — R15 cumulative authority (27 November 2026 KST)

The authority PDF contains the original 98-page R14 main followed by the eight-page R15 supplement. Read the supplement first for current scope and AUDIT_R15.md for the proof ledger. R15 adds all-coordinate Gaussian box counting, a full-field approximate sampler for the conjugate-paired class, and near-symmetry Fourier doping control. It uses the November 2026 Chen–Liu counting theorem as an imported mathematical result, not an implemented or benchmarked subroutine. The universal doped strong-coupling problem is not closed.

## Reproduce
From archive root:

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=1 python code/verify_r15.py
    OPENBLAS_NUM_THREADS=1 python code/verify_r14.py
    (cd source && pdflatex -interaction=nonstopmode -halt-on-error r15_supplement.tex && pdflatex -interaction=nonstopmode -halt-on-error r15_supplement.tex)

The original main master is `source/fermion_sign_structural.tex`; run its two pdflatex passes from `source/` to rebuild the main. `r15_supplement.tex` is self-contained. The supplied verifier uses a small exponential enumeration oracle, not the imported FPRAS. Theoretical continuous sampling uses ideal uniforms; finite-bit results refer to labels. Regression runs may rewrite their JSON files. No external solver used. No fonts distributed.
