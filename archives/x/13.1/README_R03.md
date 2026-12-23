# Universal Quantum Simulation — R03

Latest cumulative manuscript dated 2026-12-01 KST. Read UQS_R03.pdf and STATUS.md first. R01/R02 proofs are retained in the cumulative LaTeX source; historical status and data are included without duplicate manuscript PDFs.

## Reproduce R03

```sh
python -m pip install -r requirements.txt
python r03_exact_ring.py
python r03_native_qsp.py
python r03_bounds.py
pdflatex -interaction=nonstopmode -halt-on-error UQS_R03.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R03.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R03.tex
```

- `r03_exact_ring.py`: exact rational/integer certificates for three commutator spectra, all 16 lower-cost circuits, 100-gate winner; writes `r03_exact_ring.json` and `twisted_ring_r03.qasm`.
- `r03_native_qsp.py`: rational native ancilla-control word certificates, reading retained `gqsp_results.json`. Its angle-finding proposals may be floating point, but acceptance is rationally certified. The long words are stored as signed repeat counts; the walk is still an abstract oracle.
- `r03_bounds.py`: exact free-field mode/occupation counts and error bound; local light-cone and Pauli reconstruction example calculations, with floating reference comparisons clearly labeled. Writes `r03_bounds.json`.
- `R03_REPLAY.log`: recorded successful local re-execution output and environment.
- `SHA256SUMS.txt`: hashes of all included files except itself; check with `sha256sum -c SHA256SUMS.txt` before rerunning. JSON floating reference results or compiled PDFs may vary in the last digits/metadata across environments.
- Historical R01/R02 scripts/results and GitHub/Deepnote records retained; they are not new R03 runs.

All calculations use dimensionless units unless otherwise specified. No experimental data or new external solver output are claimed. The proof domains and remaining open physical tasks are stated in the manuscript and STATUS.md.
