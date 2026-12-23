# NMQ R06 — Slim cumulative authority package

1 December 2026 (KST). Single integrated English A4 manuscript, R01–R06. Prior code, data, figures and requirements preserved byte-for-byte. Historic R05 status and readme are in `data/r05_historical_*`. No obsolete PDFs or nested ZIPs.

## R06 reproducibility
From this directory (Python and NumPy; no specialized external solver required):

```sh
sha256sum -c SHA256SUMS.txt
python code/r06_learning_checks.py
python code/r06_energy_slew.py
python code/r06_exchange.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

- `r06_learning_checks.py` verifies exact rational constants and finite illustrative causal matrices. The collective and nonadaptive incoherent minimax theorems are analytical, with detailed proofs in sections 33 and 34. The collective theorem uses the published random purification channel theorem. No collective hardware measurement was performed.
- `r06_energy_slew.py` tests 256 rational ramp identities and certifies the illustrative SI energy through rational bisection.
- `r06_exchange.py` evaluates a two-scenario two-knot exchange control using exact signed integer operations and rational enclosure bounds. 309,863 feasible cells counted across grid refinements. Propagation and continuous cell error bounds are proved in section 35. The result is an exact rational interval for the optimum in the stated waveform family.
- `data/r06_*_certificate.json` contains certificates; corresponding logs and provenance included. `figures/r06_*.pdf` contain the two new plots. Prior code/dependencies and earlier execution receipts are retained.
- `STATUS.md` is the latest scope/closure audit. Prior QuTiP/Deepnote executions remain historical R04 selected case checks. No new GitHub Actions run, no GitHub write, no paid compute.

Verify archived files before regeneration; regeneration may change PDF timestamps, logs or platform metadata. All observations in R01–R05 are synthetic; R06 does not add shots. The physical exchange example uses stipulated calibration and is not a calibrated experimental device.
