# AQS R11 — cumulative research package
14 December 2026 KST. Integrated English A4 manuscript, source, data, proofs, code and execution records. See STATUS.md for exact scope, and BLUEPRINT.md for prospective control/readout architecture.

## Verify and replay
Verify before replay (replay may overwrite regenerated R11 CSVs and certificates). Python/NumPy/SymPy local computation; no specialized solver required.
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=2 python code/r11_construct.py
OPENBLAS_NUM_THREADS=2 python code/r11_noise.py
OPENBLAS_NUM_THREADS=2 python code/r11_balanced.py
```
- `r11_construct.py`: 465 complete-grid and 453 trace-erasure rows; exact reconstruction identities. Uses the retained R8 15-symbol dictionary.
- `r11_noise.py`: exact minimax primal/dual witnesses for R8/R10/R11 frames; full 18-symbol dictionary and dual; 683-row noise-optimal independent-pair design.
- `r11_balanced.py`: GF64/GF32 polynomial arrays, exact marginals, overlapping-support score computation and exact synthetic 3-local recovery. Preserve multiplicities in the 4096-row frame.
- CSVs, JSON certificates and stdout logs in `data/`. For R11 pure 15-symbol frames, use `r8_pure_basis_15.csv`; for R11 18-symbol and balanced frames, use `r11_basis_18.csv`. Axes 1=X, 2=Y, 3=Z; sign +/-1. Dual file contains twice the actual 15x18 inverse weights.

Older replay commands and metadata: `data/r10_readme_history.md`, `data/r9_readme_history.md` and earlier historical files. Existing code/data/requirements preserved, including unsuccessful verification logs. Prior GitHub Actions and QuTiP outputs remain historical, not newly executed. The 209 setting certificate remains from R9; R11 does not rerun it. The experimental record is Zenodo DOI 10.5281/zenodo.17750419 (CC BY 4.0). Raw public ZIPs are not included; new downloads failed. See `data/r11_raw_download.log` and prior external provenance. No guessed codebook or physical refit.

## Compile
```
pdflatex -interaction=nonstopmode -halt-on-error AQS_R11.tex
pdflatex -interaction=nonstopmode -halt-on-error AQS_R11.tex
```
Latest cumulative PDF only. Previous proof sections and old code/data are retained; earlier PDFs and nested parent ZIP not duplicated. Internal SHA256 manifest and external ZIP SHA256 authenticate the distributed files.
