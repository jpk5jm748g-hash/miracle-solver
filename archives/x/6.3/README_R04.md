# BQED–GTSM R04 SLIM CUMULATIVE

Authority: BQED_R04.pdf (41 pages, English, A4), BQED_R04.tex. All earlier derivations retained in the cumulative text. Frozen inputs, exact arithmetic, historical logs and current status included. See STATUS.md for exact scope and unresolved proof obligations.

## Reproduce in a working copy

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=2 python verify_r04_frozen.py
    python dipole_gap_r04.py
    OPENBLAS_NUM_THREADS=2 python observables_r04.py
    python response_r04.py
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R04.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R04.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R04.tex

Frozen verification uses exact coefficients, not floating proposals. The observables script processes all five R04 cases and writes the results JSON. Reproducing results may overwrite files; check SHA-256 before executing, or use a separate working copy. Historical code and solver logs remain in the archive. No new external solver was run in R04.

To regenerate proposals (degree, exchange parity, mass, exponent):

    OPENBLAS_NUM_THREADS=2 python helium_r04.py 16,0,inf,2 16,0,finite,2 18,1,inf,1 18,1,finite,1 22,1,finite,1

The frozen inputs are the exact reproducibility basis; different hardware can yield different floating proposals. All results pertain to specified mathematical models, not a complete physical QED prediction.
