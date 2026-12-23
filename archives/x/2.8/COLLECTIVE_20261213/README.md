# Reproduction

This package preserves all 166 members of the December 2 syndrome archive, without nesting the old ZIP. The COLLECTIVE_20261213 directory holds the new proof, LaTeX, exact finite-check script, JSON output, log, and proof ledger.

From the extracted archive root, run:

    python COLLECTIVE_20261213/reproduce_collective.py

Requires Python 3, NumPy, PyMuPDF (fitz), and pdflatex with geometry, AMS, mathtools, booktabs and hyperref. This reruns the new checks and compiles the new five-page article, then concatenates seven preserved PDF inputs and that article. It does not recompile or certify all historical manuscripts. No specialist external solver or GitHub workflow is needed for these checks. The general Quantum PCP conjecture remains unproved here.

Verify the complete member manifest from the extracted archive root with `sha256sum -c COLLECTIVE_INTERNAL_SHA256.txt` BEFORE running the reproduction script (which rewrites generated output files).
