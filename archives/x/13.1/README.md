# UQS R07 — slim cumulative research package
Date: 2026-12-13 KST. Author metadata inherited from R06.

The cumulative English manuscript retains the R01–R06 proof body and adds R07 Sections 45–49. Prior raw data, code, circuit files, historical logs and prior checksums are retained. The older cumulative PDF/LaTeX are superseded by the current paper; the R06 abstract, historical README/STATUS and full original manifest are separately preserved, and the original R06 ZIP is unchanged outside this archive.

## New results
- `r07_contact.py`, `r07_contact.json`: exact rational energy-weighted midpoint and Dyson remainder certificate for the same R06 128-mode contact. 194 -> 1 Strang step; 164706 -> 611 grid gates; total error <=0.009738892865686 at hypothetical eta=1e-6. `contact_r07.qasm` (13 wires), `contact_grid_r07.qasm` (14 sites).
- `r07_wick.py`, `r07_wick.json`, `wick_local_r07.qasm`: local Wick-ordered finite-circle phi4_2 target, using known finite-volume construction. All-mode residual, one-qubit two-state compression, three rotations, E=1e-5 (free-energy class), T=0.1, coupling=0.01. Total error <=0.009123397744356 at hypothetical eta=1e-6; not a strong-coupling or arbitrary-energy circuit.
- `r07_memory.py`, `r07_memory.json`: arbitrary-CPTP-decoder reference coherence bound and exact integer search for oscillator memory dimensions [625,10100], i.e. [10,14] qubits for E=1 and eps=0.01. The paper also proves a general terminating graph-core search theorem; the arbitrary-parameter search itself is not executed.
- `r07_export_audit.py` / `.json`: independently parses new circuits, verifies gate counts and routing, runs sampled contact statevector and all one-qubit columns; diagnostic floating-point checks distinguished from rigorous arithmetic.
- `R07_LOGICAL_BLUEPRINT.pdf`, `.svg`, `r07_blueprint.py`: updated logical layouts, not fabrication data. `R07_SECTIONS.tex` contains the R07 extension for audit (also embedded verbatim in the cumulative source).
- `R07_REPLAY.log`, `R07_ENVIRONMENT.json`, `R07_INPUT_AUDIT.log`, `R07_PRIOR_PRESERVATION.json`, `SHA256SUMS.txt`: actual replay, environment and integrity records. `STATUS.md`: detailed scope and open problems.

## Reproduce
From the extracted directory (Python with NumPy and SciPy; standard pdflatex packages; CairoSVG only for recreating vector PDF):

```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python r07_contact.py
OPENBLAS_NUM_THREADS=1 python r07_wick.py
python r07_memory.py
OPENBLAS_NUM_THREADS=1 python r07_export_audit.py
python r07_blueprint.py
# optional: python -c "import cairosvg; cairosvg.svg2pdf(url='R07_LOGICAL_BLUEPRINT.svg',write_to='R07_LOGICAL_BLUEPRINT.pdf')"
pdflatex -interaction=nonstopmode -halt-on-error UQS_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R07.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R07.tex
```

No new specialist external solver or Deepnote execution. Actual physical hardware, general renormalized local QFT and unrestricted resource optimality remain open. All numbers are ideal or explicitly hypothetical unless otherwise identified.
