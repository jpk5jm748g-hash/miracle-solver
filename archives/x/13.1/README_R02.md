# UQS R02 — SLIM CUMULATIVE

Author: Han Jae Jun, Chungnam National University. Research version 2026-11-30 KST.

`UQS_R02.pdf` is the single cumulative authority PDF. `UQS_R02.tex` contains the R01 body and new R02 theorems, proofs, citations and audit. Historical R01 results and code are retained without duplicating the old PDF or TeX.

## Reproduction

Python 3.13.5 was used locally. In an isolated environment:

```sh
python -m pip install -r requirements.txt
python simulate.py
python circuit.py
python exact_certificate.py
python gqsp_certificate.py
python merged_optimizer.py
latexmk -pdf -interaction=nonstopmode -halt-on-error UQS_R02.tex
```

- `gqsp_certificate.py`: numerical spectral-factor/peeling proposals, Gaussian-rational reconstruction, exact autocorrelation and coefficient certificate. `gqsp_results.json` stores exact rational deltas and factor vectors. Degree 14 is asserted to meet vector tolerance 0.001. Exact oracle and abstract single-qubit operations are assumed; the theoretical exhaustive fallback is not executable in this file.
- `merged_optimizer.py`: all positive integer steps in the three specified families reduced to finite exact searches by the noise cap, rational error certificate, independent dense matrix check, optimized OpenQASM 3 output `twisted_ring_merged.qasm`.
- R01: `simulate.py`, `circuit.py`, `exact_certificate.py`, historical result files and original circuit `twisted_ring.qasm`.
- `github_standard_identity.yml` is the generic public smoke-test workflow source; `GITHUB_STATUS.json` records remote run, commit, environment and verbatim selected log lines. No full remote manuscript/instance validation or device run.
- `DEEPNOTE_STATUS.json` records the R01 external quota failure.
- `STATUS.md` is the current proof ledger; `STATUS_R01.md` and `README_R01.md` are historical provenance (their old version references are archival).

Run `sha256sum -c SHA256SUMS.txt` (macOS: `shasum -a 256 -c SHA256SUMS.txt`) on extracted files before reproduction; compilation or regeneration can change files. Exact proofs in the manuscript are distinct from floating-point checks. This package is not globally closed and is not peer-reviewed.
