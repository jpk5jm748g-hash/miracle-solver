# Fermion Sign Problem R16 cumulative authority

Read `FERMION_SIGN_T3_HOLONOMY_20261129_R16_AUTHORITY.pdf`, then `AUDIT_R16.md` and `STATUS.md` for precise proof scope. The preserved 98-page main and R15 source are in `source/`; R16 is `source/r16_supplement.tex`. The authority contains all historical pages and the latest supplement. No duplicate older PDF is included.

Reproduce the new small-instance algebraic checks:

    python code/verify_r16_deepnote.py

Dependencies: NumPy, SciPy; historical requirements remain in `requirements.txt`. This script consolidates the two Deepnote live blocks, with wrapper/comment/output-label changes. Run IDs, actual output, provenance and limitations are in `results/r16_deepnote_runs.json`. To compile R16: `pdflatex source/r16_supplement.tex` twice. For prior source compilation refer to archived README_R15.md and README_R14.md. Verify archive files with `sha256sum -c SHA256SUMS.txt` from the package root.

The new analytic algorithms invoke standard KP theory and the R15 Chen--Liu preprint counter. Only small exhaustive test oracles were executed. Do not interpret numerical identity checks as an implementation of a scalable FPRAS or a resolution of generic doping.
