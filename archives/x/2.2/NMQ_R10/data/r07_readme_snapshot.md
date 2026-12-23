# NMQ R07 — Slim cumulative package

Authority manuscript: `manuscript.pdf` (73 A4 pages) and `manuscript.tex`. R01–R06 results, numerical inputs, code, figures and external solver records are retained. See `STATUS.md` for proof domains and residual obligations.

## New R07 reproducibility
From this directory:

```
python code/r07_adaptive_checks.py
python code/r07_full_waveform.py
```

Both scripts use the Python standard library and generate exact rational JSON certificates under `data/`. The first checks finite examples of the analytic KL inequalities; the proof itself is in the manuscript. The second certifies the chosen waveform and the strict all-waveform upper bound. `python code/r07_candidate_search.py` is an optional NumPy/SciPy floating-point candidate locator (executed); its output is not a certificate. Historical dependencies and scripts are kept. Build the integrated PDF by running `pdflatex manuscript.tex` until references stabilize (normally 2–3 passes). Verify `sha256sum -c SHA256SUMS.txt` before reproducing outputs. The manifest records the delivered snapshots, so rerunning scripts may change generated logs or data formatting in another environment.

The new theoretical adaptive/full-comb result and fixed block result do not assume Gaussian environmental noise. The full-waveform bound applies only to the declared R06 model and constraints. No new measured device data or claims of universal perfect control. No new external solver execution; historic logs retained.
