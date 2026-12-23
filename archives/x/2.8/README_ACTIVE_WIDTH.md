# Frozen R62 + joint addenda, 28 November 2026

The prior 143 archive members are preserved byte-for-byte. The new independent article is `QPCP_ACTIVE_WIDTH_20261128.tex` / `.pdf`. The full presentation is the concatenation of R62, 25 November joint, 26 November exact transfer, 27 November register consistency, and 28 November active-width articles, in that order. The combined PDF is provided separately to avoid storing a duplicate copy of all earlier pages in the ZIP.

Requirements: Python 3, SymPy, PyMuPDF, and a standard LaTeX installation with latexmk, lmodern, amsmath, amssymb, amsthm, mathtools, geometry, booktabs, microtype and hyperref.

Run `python verify_active_width.py` for the finite exact arithmetic checks. Run `latexmk -pdf -interaction=nonstopmode -halt-on-error QPCP_ACTIVE_WIDTH_20261128.tex` to compile the new article, or `python reproduce_active_width.py` to run both and reconstruct the combined PDF. The script depends on the earlier PDFs preserved in the archive, not on rebuilding all older manuscripts. The published PCPP assignment-tester theorem is invoked in the analytic proof; an implementation of that theorem is not supplied here. See the proof ledger for the precise remaining general-QPCP obstacle.
