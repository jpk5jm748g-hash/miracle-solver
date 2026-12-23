# Register consistency continuation

General Quantum PCP: **NOT CLOSED**. Read the 7-page English addendum and REGISTER_PROOF_LEDGER.md. The original 134 archive entries are unchanged; the new addendum extends the 292-page presentation authority to 299 pages. No numbered revision of the historical source is introduced.

Reproduce the new proofs' finite checks using `python verify_register_consistency.py` (NumPy and SymPy). The theoretical proofs do not rely on the finite checks. Compile the new TeX twice with `pdflatex -interaction=nonstopmode -halt-on-error QPCP_REGISTER_CONSISTENCY_20261127.tex`. Build the cumulative presentation PDF with `python reproduce_register.py` (PyMuPDF). The original R62 and the two earlier addenda are retained as archived PDFs; these earlier papers are not recompiled in this pass. The internal SHA256 manifest covers every other archive member. Verification of bytes and reproducibility is not verification of every historical theorem.
