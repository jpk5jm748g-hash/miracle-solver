# BQED–GTSM R07 SLIM CUMULATIVE

Authority: BQED_R07.pdf and BQED_R07.tex, complete cumulative English manuscript. R01–R06 derivations and calculation records retained; previous authority PDF/TEX omitted to avoid duplicate versions. SHA256SUMS_R05.txt and SHA256SUMS_R06.txt are historical original manifests, not current ones. See STATUS.md for exact scope, failures, and unresolved tasks.

## Reproduce in a working copy
```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verify_spectral_r07.py
OPENBLAS_NUM_THREADS=1 python verify_isotope_r07.py
python budget_r07.py
python nuclear_r07.py
# Optional fresh proposals and longer exact residual tests:
OPENBLAS_NUM_THREADS=1 python spectral_r07.py
OPENBLAS_NUM_THREADS=1 python weighted_r07.py
OPENBLAS_NUM_THREADS=2 python isotope_r07.py 22
OPENBLAS_NUM_THREADS=2 python energy_stream_r07.py
pdflatex -interaction=nonstopmode -halt-on-error BQED_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R07.tex
```
Frozen replay uses the inherited R06 interval matrices. Reconstructing those matrices is optional (`python verify_r06_frozen.py response --matrix`) and was not executed in R07. `spectral_r07_initial.py` and its frozen result record the intermediate certificate without the orthogonal trace refinement. Fresh floating proposals may differ by hardware and optimizer version. The failed degree-32 dense proposal and weaker completed retry are not substitutes for the stronger degree-30 energy result. See README_R06.md for inherited scripts.

All current artifacts are in the manifest, except the manifest itself. The full physical QED and precision spectroscopy targets are NOT CLOSED.
