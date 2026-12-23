# NMQ R08 — Slim cumulative package
Authority manuscript: `manuscript.pdf` (80 A4 pages) and `manuscript.tex`.
R01–R07 numerical inputs, certificates, historical solver records, code and figures are retained. The R08 study adds pure causal-comb learning, a variable-block information converse, tighter continuous exchange-control bounds, and a prospective exchange-memory test-module design.

## Reproducibility
From this directory, verify `sha256sum -c SHA256SUMS.txt` before execution. The new local environment is recorded in `requirements-r08.txt` and `data/r08_provenance.txt`.

```
python code/r08_learning_checks.py
python code/r08_exchange.py
python code/r08_device.py
python code/r08_figures.py
```

The exchange certificate uses the archived rational candidates; optionally run `python code/r08_candidate.py` first to rerun the floating-point candidate search (SLSQP/Numba); a changed optimizer may select different candidates. The rational exchange checker independently evaluates the full-class upper bound and candidate feasibility/lower bounds. Device code integrates the effective Lindblad model and computes the independent analytical robustness budget. `data/r08_area_bound.csv` records all scalar area-cell bounds, `data/r08_device_scenarios.csv` records all 18 numerical device scenarios. The arithmetic checks supplement the analytical proofs; they do not substitute for them.

Compile `pdflatex manuscript.tex` until references stabilize (three passes executed). In `design/`, compile `pdflatex blueprint.tex` to rebuild the one-page conceptual interface drawing; it uses the figure under `figures/`. `design/waveform.csv` provides the guarded 49-node voltage command. This is not a fabrication mask or verified physical implementation.

No new external solver or paid computation was required. No hardware measurements were made. See `STATUS.md` for exact theorem domains, outstanding obligations and assumptions. All previous measurements counted in the manuscript are synthetic.
