# ACTIVE QNANO R6
Single cumulative English manuscript (58 A4 pages) with R1–R6, author as in R5. R6 adds robust resonant coupling, a finite-time pulse variational optimum, correlated quantum pump reuse and a rank-deficient port certificate.

## Reproduction
Run `python verify_r6.py > reproduced_r6.json` in the package directory; compare with `verification_r6.json` using `cmp`. The new verifier uses only Python standard-library arithmetic. The previous scripts, historical logs, figures and status ledgers are retained. Earlier scripts have their own requirements; consult historical READMEs. No external solver run was needed for R6.

Build with `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` three times. `sha256sum -c SHA256SUMS` checks the delivered files. Build artifacts are not part of the archive. R6 exact numerical certificates are model-specific, not measurements. See STATUS.md for remaining physical obligations and previous STATUS_R3.md–STATUS_R5.md for historical scope.
