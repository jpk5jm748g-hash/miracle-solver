# Fermion sign problem R18 cumulative package
1 December 2026 KST. Authority PDF: 125 historical pages plus 9 R18 pages (134 total). Historical sources and results retained; see AUDIT_R18.md and STATUS.md for limitations.

## Reproduce R18
From this directory, `python code/verify_r18.py` and `python code/two_slice_qmc_r18.py` (NumPy 2.3.5, SciPy 1.17.0 used, Python 3.13.5). The latter is a correlated floating-point prototype. Set OPENBLAS_NUM_THREADS=1 for reproducible resource use. Check output against results/r18_results.json and results/r18_qmc_results.json; minor machine-dependent numerical deviations are expected.
Compile `source/r18_supplement.tex` twice with pdflatex. Prior source files and README versions are preserved for earlier material. The Authority PDF is the cumulative reading version, not a single journal-ready article.
`sha256sum -c SHA256SUMS.txt` checks every payload file; the historical parent manifest is retained for provenance only.
