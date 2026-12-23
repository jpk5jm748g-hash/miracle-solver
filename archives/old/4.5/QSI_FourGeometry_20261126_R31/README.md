# Quantum spin ice — QSI-31 cumulative research package
26 November 2026 (KST); Han Jae Jun, Chungnam National University.

Authority PDF: QSI_FULL_A4.pdf (37 Main + 33 Supplement = 70 A4 portrait pages). Sources: main.tex, supplement.tex, qsi_preamble.tex. QSI-01–30 results, figures, code and data are retained. Current proof ledger: QSI31_PROOF_LEDGER.md; historical ledgers retain their earlier scope.

New: volume-uniform finite-time local fourth-order normal-form comparison, fixed-resolution same-state correlation transfer, momentum-resolved quadratic transverse ring spectral lower weight, first-order two-charge mobility and bandwidth, local thermal positivity, and Gaussian/seam finite-time comparison. The complete fixed-coupling microscopic Coulomb and monopole phase problem remains open as itemized in STATUS.md.

Reproduce in Python and pdfLaTeX (verify the delivered hashes first):
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python certify_interfaces_R31.py
python plot_interfaces_R31.py
OPENBLAS_NUM_THREADS=1 python tests.py
OPENBLAS_NUM_THREADS=1 python certify_core_R30.py
OPENBLAS_NUM_THREADS=1 python certify_geometry_R30.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error supplement.tex
pdflatex -interaction=nonstopmode -halt-on-error supplement.tex
pdfunite main.pdf supplement.pdf QSI_FULL_A4.pdf
```
Regeneration can change metadata and floating-point bytes. New finite plots are regressions or analytic bounds, not experimental spectra.
