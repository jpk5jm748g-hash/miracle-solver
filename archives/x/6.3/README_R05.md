# BQED–GTSM R05 SLIM CUMULATIVE

Authority: BQED_R05.pdf (47 pages, English, A4), BQED_R05.tex. Prior derivations are retained in the cumulative text. Historical calculation scripts, results, and logs are retained. Old authority PDFs/TEX are excluded to avoid duplication. R05 adds two finite-mass continuum energy certificates, actual vector-resolvent residual integration, and a trace-subtracted force tail. See STATUS.md for scope and limitations.

## Reproduce in a working copy

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    OPENBLAS_NUM_THREADS=2 python verify_r05_frozen.py
    OPENBLAS_NUM_THREADS=2 python observables_r05.py
    OPENBLAS_NUM_THREADS=2 python check_vector_identities_r05.py
    OPENBLAS_NUM_THREADS=2 python response_r05.py he_r04_22_1_finite.json observables_r04_results.json 4
    OPENBLAS_NUM_THREADS=2 python vector_tail_r05.py
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R05.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R05.tex
    pdflatex -interaction=nonstopmode -halt-on-error BQED_R05.tex

The frozen scalar inputs are verified without regenerating floating coefficients. The exact verification is a separate rerun of the same arithmetic engine. The vector-response script regenerates floating proposals then converts their exact binary values to rationals and computes certificates. Different hardware can yield different proposals and enclosures. Individual vector coefficients are not separately frozen. The saved response table is the execution output. Do not overwrite historical observables_r04_results.json, which is an input to the R05 response and tail scripts. Reproduction may overwrite current outputs; use a working copy and verify hashes before running.

Optional R05 scalar proposal regeneration (same unchanged R04 engine, so filenames retain r04):

    OPENBLAS_NUM_THREADS=2 python helium_r04.py 26,1,finite,1 20,0,finite,2

All current conclusions concern explicitly specified mathematical models. Prior external run logs are historical; no new external runs or repo changes in R05. No complete all-order QED solution, experimental anomaly resolution, or priority claim.
