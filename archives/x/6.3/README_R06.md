# BQED–GTSM R06 SLIM CUMULATIVE

Authority: BQED_R06.pdf (52 pages, A4 English), BQED_R06.tex. R01–R05 derivations and calculation records are retained in the cumulative manuscript and archive; old authority PDF/TEX removed to avoid duplicate versions. SHA256SUMS_R05.txt is the historical original manifest, not a manifest of R06. All current files except the current manifest itself are covered by SHA256SUMS.txt.

## Reproduce in a working copy

```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=2 python sector_r06.py
OPENBLAS_NUM_THREADS=2 python verify_r06_frozen.py energy
OPENBLAS_NUM_THREADS=2 python odd_rellich_r06.py
OPENBLAS_NUM_THREADS=2 python observables_r06.py
OPENBLAS_NUM_THREADS=2 python verify_r06_frozen.py response
OPENBLAS_NUM_THREADS=2 python refine_response_r06.py
python budget_r06.py
pdflatex -interaction=nonstopmode -halt-on-error BQED_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R06.tex
```

The response replay verifies 139 nodes with stored interval matrices and frozen vector coefficients. To rebuild the exact integral matrices as well, use `python verify_r06_frozen.py response --matrix`. This optional matrix rerun was not performed in R06. To regenerate scalar proposals, use `python helium_r04.py 30,1,finite,1` (unchanged R04 engine, filename prefix retained); this may produce different floating proposals on other hardware. The frozen scalar recheck does not need proposal generation. For a fresh vector calculation remove `response_r06_matrix.json` in a working copy and run `python response_r06.py 5`; re-generated proposals can differ. Do not overwrite the archived baseline when reproducing. The exact certificates and their limitations are summarized in STATUS.md.

Historical external solver logs are not R06 external verification. The remaining physical QED problem is NOT CLOSED.
