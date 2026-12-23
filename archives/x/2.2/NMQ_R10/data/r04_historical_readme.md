# NMQ R04 — Cumulative research package

**Rigorous Non-Markovian Quantum Dynamics, Environmental Memory and Universal Multi-Time Information Transport**

English authority manuscript by Han Jae Jun, Chungnam National University. R01–R03 are retained and the new multi-time information transport research is merged into R04. One current PDF (46 portrait A4 pages), one LaTeX source, figures, scripts and certificates. All new data are synthetic, exact model records, or independently executed numerical checks, not hardware measurements.

## Verify and reproduce
From the package root, before regenerating any files:

```sh
sha256sum -c SHA256SUMS.txt
python code/r04_sdp_exact_certificate.py
python code/r04_exact.py
pdflatex manuscript.tex
pdflatex manuscript.tex
pdflatex manuscript.tex
```
The manifest verifies the delivered bytes, not regenerated floating-point plots or PDFs, whose hashes can vary across environments. The SDP certificate uses Python standard-library rational arithmetic only. The plotting/statistical script requires NumPy and Matplotlib. Earlier reproduction scripts remain in `code/` and their records in `data/`.

## External solver
The external QuTiP 5.3.1 and SciPy executions were carried out in an isolated notebook on the existing shared Deepnote project. See `data/r04_deepnote_runs.json` for notebook URL, run IDs, block IDs, content hashes, output and statuses. `code/r04_qutip_crosscheck.py` is the packaged reproduction script using retained cumulative data; the actual externally executed selected benchmarks are evidenced by the recorded run outputs. `code/r04_deepnote_solver.py` reproduces the SLSQP candidate generation block; execute externally, not as a replacement for the independent exact certificate. The CVXPY attempt failed because the module was absent; the subsequent SLSQP primal stopped at its iteration limit, so only the repaired rational primal/dual certificate supports the rigorous bound. No other project was stopped and no new machine was required.

## New R04 files
- `data/r04_exact_summary.json`, `r04_retention_exact.csv`, `r04_flag_counts.csv`: exact memory-retention curves, flag counts and confidence ledger.
- `data/r04_deepnote_runs.json`, `r04_deepnote_sdp.json`: external run evidence and candidate arrays.
- `data/r04_sdp_certificate.json`: exact rational primal and dual matrices, feasibility checks and objective interval.
- `code/r04_exact.py`, `r04_sdp_exact_certificate.py`, `r04_qutip_crosscheck.py`, `r04_deepnote_solver.py`: reproducible calculations and external solver source.
- `data/r03_historical_status.md`: preserved R03 scope and historical blockers, superseded where R04 explicitly resolves them.
- `STATUS.md`: final R04 verification status and remaining obligations.

The memory retention law is exact for the stated SWAP/depolarizing storage model, not a universal lifetime-to-fidelity relation. Universal perfect recovery in every environment is false without access and resource hypotheses. The finite causal-strategy SDP is an operational control model; arbitrary device-specific energy-constrained synthesis and measurements are not claimed.
