# Deterministic 3D pinned quartic thermal transport — V195 cumulative

**2026-11-23 KST | Han Jae Jun | Chungnam National University**

## Authoritative result

`DIRECT_HAMILTONIAN_THERMAL_V195_INTEGRATED_20261123.pdf` is the one cumulative English manuscript, **544 A4 pages**; `DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex` is its integrated source. The **three newly proved pages** appear in `V195_PASSIVE_EXACT_MORI_MEMORY_AND_FORCE_CURVATURE_ADDITION.tex` and `V195_APPENDIX_EXTRACT_20261123.pdf`.

The exact original 3D Hamiltonian and its canonical Gibbs ensemble are unchanged. V195 establishes strict conditional force fluctuations, an original-versus-effective momentum autocorrelation quadratic defect, the bounded exact Mori-Schur memory equation with a volume-uniform positive-real test, and strong resolvent recovery of the original deterministic Liouville flow.

**Scientific target status:** original bulk zero Drude, finite strictly positive Green-Kubo DC, and nonlinear `N²` Fourier hydrodynamics remain **NOT CLOSED**. Positivity at high/finite regulator is not used as evidence for zero-frequency decay.

## Independent reproducibility

Run from the extracted slim ZIP (Python needs NumPy, SciPy, PyMuPDF for checks):

```bash
python verify_v195.py
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V195_CUMULATIVE_SOURCE.tex
```

The integrated source preserves original embedded V191 PDF pages and all preceding LaTeX modules and figures; previous superseded full PDFs are not redundantly shipped in the slim ZIP. `verify_v195.py` has 17,601 finite-dimensional and original-graph checks; these are not a proof of the long-time thermodynamic limit.

## Verification record

- `PROOF_AUDIT_V195_KO.md`: Korean detailed theorem-by-theorem exact proof audit.
- `STATUS_V195.csv`: scoped CLOSED and original NOT CLOSED endpoints.
- `V195_VERIFICATION.json`: numerical checking result.
- `MANIFEST_V195.json` and `SHA256SUMS_V195.txt`: cumulative integrity.
