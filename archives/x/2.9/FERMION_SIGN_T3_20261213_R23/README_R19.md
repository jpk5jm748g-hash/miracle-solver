# Fermion Sign Problem — R19 cumulative slim package

Latest integrated authority contains the unmodified R18 PDF pages followed by the R19 English proof supplement. Source files and historical verification code/results are preserved, with only the latest cumulative PDF included. All material is internal research, not a publication acceptance or universal solution claim.

## Reproduce R19
Run from the archive root using Python 3.13 or a compatible Python, NumPy and SciPy:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_r19.py
```

The script writes `code/r19_results.json` and prints JSON. The archived actual run is in `results/r19_results.json` and `results/r19_stdout.txt`. Floating-point test code is not a certified full rational FPRAS. The mathematical bit-complexity argument is in the supplement.

Compile the standalone new supplement twice with pdflatex:

```sh
cd source
pdflatex -halt-on-error r19_supplement.tex
pdflatex -halt-on-error r19_supplement.tex
```

Verify package before running reproduction (generated outputs may change the local tree): `sha256sum -c SHA256SUMS.txt`. See STATUS and AUDIT_R19 for proof scope and outstanding obligations. No additional remote solver was used in R19.
