# Direct Hamiltonian Thermal — V183 cumulative

**Han Jae Jun, Chungnam National University** · 2026-11-12 (KST)

The 519-page A4 cumulative manuscript contains the unchanged existing proof corpus and a new 3-page Appendix V183: finite-clock resolvent certificates for the exact pinned three-dimensional quartic Hamiltonian.

## New precise result

An explicit even Liouvillian all-chaos trial approximates the optimal finite-volume positive-regulator variational objective with uniformly bounded difference m_* exp(-2Mr²). Its time kernel can be truncated and discretized so that a finite number O(n³ log³ n) of *actual original Hamiltonian current time samples* produces a trial whose objective tends to the genuine bulk Drude mass D_g on N=n⁴, r=1/n.

**The value of D_g is not determined by this theorem.** The three original endpoints (D_g=0, strictly positive finite DC conductivity, nonlinear N² Fourier law) remain NOT CLOSED.

## Files

- `DIRECT_HAMILTONIAN_THERMAL_V183_CUMULATIVE_SOURCE.tex`: authoritative cumulative LaTeX.
- `DIRECT_HAMILTONIAN_THERMAL_V183_INTEGRATED_20261112.pdf`: authoritative cumulative A4 PDF, 519 pages.
- `V183_FINITE_CLOCK_RESOLVENT_CERTIFICATE_ADDITION.tex`: new standalone theorem module.
- `V183_APPENDIX_EXTRACT_20261112.pdf`: new 3-page addition.
- `verify_v183.py`, `V183_VERIFICATION.json`: independent numerical consistency checks, separate from proofs.
- `PROOF_AUDIT_V183_KO.md`, `STATUS_V183.csv`, `BUILD_NOTES_V183.md`: verification ledger and construction notes.
- Historical `.tex`, `.py`, and proof audits are retained for traceability. Obsolete integrated PDFs and previous cumulative master `.tex` files are omitted to keep the ZIP slim.

## Reproduce

```
python verify_v183.py
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V183_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V183_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V183_CUMULATIVE_SOURCE.tex
```
