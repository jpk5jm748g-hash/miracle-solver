# Fermion sign problem — cumulative R14 (27 November 2026 KST)

Read the latest 98-page PDF and AUDIT_R14.md. Prior theorem bodies and R11--R13 audits remain. R14 proves a uniform plaquette sign obstruction, an actual atomic variance lower bound for the R13 estimator, and interaction-adapted continuous-time counting and full-HS sampling. The three unrestricted goals are not jointly closed.

## Reproduce (archive root)

    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=1 python code/verify_r14.py
    OPENBLAS_NUM_THREADS=1 python code/verify_r13.py
    (cd source && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex && pdflatex -interaction=nonstopmode -halt-on-error fermion_sign_structural.tex)

Check `sha256sum -c SHA256SUMS.txt` before reproducing. Executions can overwrite numerical result files. The supplied R14 script implements the continuous-time pivot estimator and atomic-reference independence MH (grand canonical numerical examples). The exact Bernoulli-factory subroutine is imported as a published theorem, not implemented. Theoretical fixed-sector dynamic programming and bounded-block extension were not benchmarked. Numerical examples use double precision and are not interval certificates. The declaration inventory does not certify all prior proofs.
