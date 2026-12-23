# BQED–GTSM R08 SLIM CUMULATIVE
Authority: BQED_R08.pdf and BQED_R08.tex, cumulative English research manuscript. R08_extension.tex is the additive extension source. Historical data, code, failures and verification records retained; previous authority PDF/TEX omitted to avoid duplicate versions. Prior README, STATUS and manifests are archived. See STATUS.md for model scope and unresolved physical obligations.

## Reproduce in a working copy
```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verify_r08.py
# Optional full exact energy replay (several minutes):
OPENBLAS_NUM_THREADS=2 python verify_r08.py --energy
# Fresh source-transfer and moment calculations, preserving original archive:
OPENBLAS_NUM_THREADS=1 python response_r08.py
OPENBLAS_NUM_THREADS=1 python isotope_r08.py
OPENBLAS_NUM_THREADS=1 python spectral_r08.py
OPENBLAS_NUM_THREADS=1 python spectral_tail_r08.py
python nuclear_r08.py
python isotope_update_r08.py
python budget_r08.py
# Fresh degree-32 proposal: remove energy_r08_trial.json in a working copy only.
OPENBLAS_NUM_THREADS=2 python energy_r08.py
pdflatex -interaction=nonstopmode -halt-on-error BQED_R08.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R08.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R08.tex
```
All proof intervals use archived rational coefficients or independently certified inherited matrix intervals. The spectral dual replay does not use the floating LP optimizer. The 90-digit energy run needs sufficient RAM (approximately 3 GB peak on this runner); floating proposals may vary by platform. `verify_r08.py --energy` can rerun the exact frozen scalar calculation; this second full calculation was not executed during R08. Previous scripts and detailed reproduction instructions are in README_R07.md and earlier versions. Full physical QED is NOT CLOSED.
