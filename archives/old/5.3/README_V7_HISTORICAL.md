# Quantum vortex dynamics V7 (cumulative)

Read STATUS.txt first. QUANTUM_VORTEX_V7.pdf and .tex are the cumulative manuscript. The earlier main PDFs and TeX sources are omitted from the slim archive; historical statuses, source data and verification scripts remain. Earlier status files describe their own revisions, not current closure.

## Reproduce
From the extracted directory:

```sh
sha256sum -c SHA256SUMS.txt
python overlap_v6.py
python verify_v7.py
pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V7.tex
pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V7.tex
```

The V6 rational verification uses the frozen jets and standard-library Fraction arithmetic; its output was reproduced byte-for-byte in this revision. The V7 ring-spectrum and triad illustrations use Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and Matplotlib. They are floating-point checks, not interval certificates. The V7 mathematical proofs are in the single integrated manuscript; no independent peer review or proof-assistant verification is asserted. Recompilation may change PDF bytes.

No specialized remote solver was required; no GitHub Actions, Deepnote, developed turbulence DNS or helium many-body simulation was executed. All unpublished material remains local to the deliverable.
