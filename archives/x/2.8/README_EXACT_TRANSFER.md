# Joint four-geometry transfer addendum (2026-11-26 KST)

This package preserves the 125 payloads of the 25 November joint archive and adds a five-page exact-transfer paper, source, finite verification, ledger and reproduction audit. The main new result is exact affine energy transfer for supplied classical-control local quantum families with polynomial-size, possibly noncommuting quantum blocks. It does not solve the general quantum PCP conjecture.

- Verify `sha256sum -c EXACT_TRANSFER_INTERNAL_SHA256.txt`.
- Run `python verify_exact_transfer.py` (Python 3 + NumPy).
- Compile the new paper with two `pdflatex -halt-on-error -interaction=nonstopmode QPCP_EXACT_TRANSFER_20261126.tex` passes.
- Run `python reproduce_exact_transfer.py` (PyMuPDF) to generate the cumulative PDF from the archived R62 and joint PDFs and the new paper. Recompilation of the archived R62 is described in its retained README.
- Previous proofs and code remain as historical material. The new finite example is not an implementation of asymptotic classical or quantum PCP verification.
