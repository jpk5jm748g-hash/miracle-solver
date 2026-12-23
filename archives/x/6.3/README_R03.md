# BQED–GTSM R03 SLIM CUMULATIVE

Authority: BQED_R03.pdf (35 pages, English, A4), BQED_R03.tex. Earlier derivations preserved in the cumulative manuscript; duplicate PDFs/TEX excluded. Prior numerical data and verification logs retained. R03 new results: symmetry-resolved helium energy enclosures, stronger singular-observable estimates, interacting Bethe-logarithm spectral tail and coarse intervals, regularized matching stability theorem.

## Reproduction (working copy)

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=2 python verify_r03_frozen.py
    OPENBLAS_NUM_THREADS=2 python observables_r03.py
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R03.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R03.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R03.tex

The full frozen verification can take longer than local per-command execution limits. The representative independent recheck actually performed is in verify_r03.log. All frozen trials were certified on initial generation. The four observable cases completed separately; run the script in a working copy, not against the manifest. Floating SVD merely proposes integer coefficients and does not enter certification. Exact frozen data, rather than floating proposals, are the reproducibility basis. To regenerate individual proposals, for example:

    OPENBLAS_NUM_THREADS=2 python helium_r03.py 14 0 inf 2 residual
    OPENBLAS_NUM_THREADS=2 python helium_r03.py 16 1 inf 1 residual
    OPENBLAS_NUM_THREADS=2 python helium_r03.py 14 1 finite 1 residual

Arguments: degree, exchange parity (0 even/1 odd), mass (inf/finite), rational exponent zeta, proposal criterion. The finite mass is the fixed rounded mass ratio defined in the manuscript. Prior verification scripts remain available: verify_frozen.py, verify_r02_frozen.py, bethe_cert.py, hydrogen_r02.py, qed_verify.py. No new external solver runs in R03. See STATUS.md for limitations and open proof obligations.
