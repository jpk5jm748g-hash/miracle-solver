# BQED–GTSM R09 SLIM CUMULATIVE
Authority: BQED_R09.pdf and BQED_R09.tex (cumulative English manuscript). R09_extension.tex is the additive source. Historical code, data, failure logs and extensions preserved. Prior README, STATUS, and checksums archived. Superseded full PDF/TEX excluded to avoid duplicate authority files; old derivations remain in new source. See STATUS.md for exact scope and remaining tasks.

## Reproduce in an isolated working copy
```sh
sha256sum -c SHA256SUMS.txt
python -m pip install -r requirements.txt
# Complete frozen energy replay, takes several minutes:
OPENBLAS_NUM_THREADS=1 python verify_r08.py --energy >verify_r08_energy_r09.log
OPENBLAS_NUM_THREADS=1 python sector_r09.py
OPENBLAS_NUM_THREADS=1 python tail_force_r09.py
OPENBLAS_NUM_THREADS=1 python spectral_r09.py
OPENBLAS_NUM_THREADS=1 python breit_r09.py
OPENBLAS_NUM_THREADS=1 python nuclear_r09.py
OPENBLAS_NUM_THREADS=1 python verify_r09.py
python budget_r09.py
pdflatex -interaction=nonstopmode -halt-on-error BQED_R09.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R09.tex
pdflatex -interaction=nonstopmode -halt-on-error BQED_R09.tex
```
`verify_r09.py` uses the frozen dual coefficients without rerunning LP and checks the rank comparisons from the stored exact matrices. Earlier versions have reproduction instructions in archived README files. Exact arithmetic and proof hypotheses apply to the named mathematical models, not the complete physical QED energy. Inherited R06 response integrals are not independently rebuilt. No new GitHub or Deepnote run. Universal theory NOT CLOSED.
