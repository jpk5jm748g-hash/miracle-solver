# UQS R06 — slim cumulative research package
Date: 2026-12-12 KST. Author metadata inherited from R05.

The 58-page English manuscript contains all R01–R05 mathematical sections plus R06 Sections 40–44. Historical README/STATUS, prior code/data, and the R02 GitHub status and log excerpt are retained. The old cumulative PDF/source are superseded by the new cumulative PDF/source; the long abstract is preserved separately. No prior ZIP is nested.

## R06 results
- `r06_field_compile.py` / `.json`: 997-dimensional original R05 matrix, 10 data qubits. Energy-weighted approximation: 125 logical gates, 189 grid gates, hypothetical total error 0.007888763845673117 at eta=1e-6. All 481 offdiagonal terms retained in separate product: 18 qubits, 85242 logical gates, 323466 grid gates, ideal channel bound 0.005616380103195514.
- `r06_translation.py` / `r06_translation_matrix.json` / `r06_translation.json`: distinct translation-averaged model; exact momentum selection (41 offdiagonal pairs). 11052 logical gates, 43088 grid gates, ideal bound 0.005552134240951763.
- `r06_contact.py` / `.json`: one-dimensional periodic repulsive point-contact model, explicit form-domain error, 128 Fourier modes, 13 logical bits and 194 Strang steps. 53738 logical gates; 164706 gates on a 14-site grid. Ideal channel bound 0.008995909429491657.
- `field_eco_r06.qasm`, `field_full_r06.qasm`, `field_full_grid_r06.qasm`, `translation_full_r06.qasm`, `translation_full_grid_r06.qasm`, `contact_r06.qasm`, `contact_grid_r06.qasm`: explicit finite evolution gate streams (contact uses a counted loop). Ideal rational-angle semantics; no full OpenQASM backend run. State encoding, reset, decoding and measurements are mathematical ideal maps, not fabricated circuits.
- `r06_export_audit.py` / `.json`: independent syntax-subset, primitive count and adjacency audit.
- `r06_blueprint.py`, `R06_LOGICAL_BLUEPRINT.svg`, `R06_LOGICAL_BLUEPRINT.pdf`: logical grid connectivity; not a fabrication CAD file.
- `R06_REPLAY.log`, `R06_INPUT_AUDIT.log`, `R06_PRIOR_PRESERVATION.json`, `SHA256SUMS.txt`: actual execution, prior input and file integrity records.

## Reproduce locally
Requires Python with NumPy and SciPy; previous requirements retained in requirements.txt. The R06 arithmetic uses Python integers/Fraction; no specialist external solver. CairoSVG is optional for rendering the blueprint SVG to PDF. From the extracted directory:

```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python r05_continuum.py
OPENBLAS_NUM_THREADS=1 python r06_field_compile.py
OPENBLAS_NUM_THREADS=1 python r06_translation.py
OPENBLAS_NUM_THREADS=1 python r06_contact.py
python r06_export_audit.py
python r06_blueprint.py
# if recreating the blueprint PDF: python -c "import cairosvg; cairosvg.svg2pdf(url='R06_LOGICAL_BLUEPRINT.svg',write_to='R06_LOGICAL_BLUEPRINT.pdf')"
pdflatex -interaction=nonstopmode -halt-on-error UQS_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R06.tex
pdflatex -interaction=nonstopmode -halt-on-error UQS_R06.tex
```
Numerical diagnostic outputs may differ across BLAS implementations; rational certificate and QASM checks are independent of those diagnostic roundoff differences. PDF bytes may differ because compiler metadata includes timestamps. The archived SHA-256 manifest verifies shipped bytes, not arbitrary recompilations.

**PARTIAL / NOT GLOBALLY CLOSED.** General renormalized local relativistic QFT, unrestricted global optimality, actual device calibration/encoding and physical energy costs remain open. R02 historic external run was a standard symbolic smoke test; no new external run or Deepnote connection. No public upload or persistent repository/Drive write occurred in R06. Prior log excerpt is retained, not the full old remote log.
