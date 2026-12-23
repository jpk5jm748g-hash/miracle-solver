# NMQ R10 cumulative research package — 2026-12-14 KST

The integrated A4 manuscript retains R01–R09 and adds R10 sections. Historical code, data, design, and figure files remain unchanged. The R09 blueprint and circuit netlist are retained, not claimed to be fabrication-ready.

## Reproduce new computations
From the archive root, with the Python dependencies in the existing requirements files (R10 used NumPy 2.3.5, SciPy 1.17.0):

```
OPENBLAS_NUM_THREADS=1 python code/r10_dyson.py
OPENBLAS_NUM_THREADS=1 python code/r10_joint.py
OPENBLAS_NUM_THREADS=1 python code/r10_phase_check.py
pdflatex -interaction=nonstopmode manuscript.tex
pdflatex -interaction=nonstopmode manuscript.tex
pdflatex -interaction=nonstopmode manuscript.tex
```

The first script is the inherited rational/integer enclosure at finer time resolution. The joint script performs floating-point projected quantum dynamics and residual diagnostics; these are not interval-certified probabilities. The phase script checks nine finite POVMs numerically; the analytical proof is in the paper. No new GitHub Actions or Deepnote execution was used. See STATUS.md and data/r10_provenance.json. Verify the manifest using `sha256sum -c SHA256SUMS.txt` before rerunning scripts (which can change generated data and logs).
