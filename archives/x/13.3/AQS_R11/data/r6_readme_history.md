# AQS R6 — cumulative English research package
1 December 2026 KST | A4 manuscript, LaTeX, code, exact and experimental data. R1–R5 preserved; only latest manuscript PDF/source included. Read STATUS.md for scope, evidence and blockers.

## R6 exact offline replay
```
OPENBLAS_NUM_THREADS=1 python code/r6_verify.py
```
Exact local superoperator recovery, graph gauge, and archived histogram minimax certificate. No new network access required. See STATUS.md for the new scope and outstanding physical evidence.

## R5 offline replay
```
python -m pip install -r requirements.txt
python code/r5_verify.py
python code/r5_check_github.py
```
First script uses exact SymPy/Fraction arithmetic for the synthetic Choi generator, finite test example, derivative and stored batch statistics. Second script validates recorded GitHub integer aggregate consistency and independent R4 agreement; it does not re-download raw files.

## Public data replay
```
python code/r5_public_replay.py
```
Network required. Zenodo DOI 10.5281/zenodo.17750419 (CC BY 4.0), credited to the original experimental data collectors; three public ZIPs and README checked by SHA-256 and MD5. The code compares all retained aggregate coordinates. The exact remote-executed workflow (three successful runs) is at the pinned commit in `data/r5_github_results.json`. This local equivalent script was syntax-checked but not network-executed locally. No unpublished research was uploaded to the public repo.

## Previous certificate replay
```
OPENBLAS_NUM_THREADS=1 python code/r4_verify.py
python code/r4_check_external.py
python code/r3_verify.py
OPENBLAS_NUM_THREADS=1 python code/exact_interfaces.py
OPENBLAS_NUM_THREADS=1 python code/replay_exact.py
```
Prior exact and floating results retain original provenance. `r4_external_replay.py --qutip` is the independent QuTiP interface previously run successfully on Deepnote. `r4_external_replay.py --experiment` reproduces prior Neel data. Raw archives remain at source, not duplicated. `data/r4_status_history.md` contains the historical status (older network failures superseded by R5). `requirements.txt` includes local dependencies; pinned external runner versions in provenance JSON.

## Manuscript compilation
```
pdflatex -interaction=nonstopmode -halt-on-error AQS_R5.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R5.tex
```
SHA256SUMS.txt verifies all packaged files other than itself. ZIP external SHA-256 supplied separately. No prior manuscript PDFs or nested archives.
