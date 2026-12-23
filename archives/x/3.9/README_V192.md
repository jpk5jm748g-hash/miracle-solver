# Direct Hamiltonian Thermal Transport V192 — reproducible cumulative package

Date (KST): 2026-11-20. Author: Han Jae Jun (Chungnam National University).

## Source and exact preservation

- `DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.tex` is the main source and the complete earlier V190 source plus the V192 original editable proof. It includes the exact original V191 2-page PDF as an immutable, already-typeset legacy input, because the V191 editable source was not available in this turn. The mathematical content of those 2 pages is also transcribed into an editable `V191_RECONSTRUCTED_EDITABLE_SOURCE.tex` for future editing. This is **not claimed byte-identical to the lost V191 source**.
- `V191_IMMUTABLE_APPENDIX_20261119.pdf` is a required 2-page compilation dependency, not a redundant integrated historical manuscript.
- The complete paper is `DIRECT_HAMILTONIAN_THERMAL_V192_INTEGRATED_20261120.pdf`; the only standalone newly-authored appendix is `V192_APPENDIX_EXTRACT_20261120.pdf`.
- All `VNNN_*ADDITION.tex` input modules and referenced figure PDFs are retained; superseded integrated PDFs are omitted.

## Reproduce

Run from this ZIP's extracted root:

```sh
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.tex
python verify_v192.py
```

The compiled filename `DIRECT_HAMILTONIAN_THERMAL_V192_CUMULATIVE_SOURCE.pdf` is the reproduced A4 537-page paper. Section/proof numbers are cumulative. Direct extraction of PDF text confirms 533/534 of the V191 prior pages after the title page are byte-for-byte equal; the single differing page 144 contains only PDF extraction spacing for `κ(s/N²)` versus `κ(s/N 2)` without any mathematical change. V191 appended pages 534–535 are identical; old LaTeX pages 2–533 otherwise equal.

## Final scope

CLOSED: V192's quantitative Gibbs-weighted cubic conditional coercivity for missing-site approximate Koopman eigenfunctions and strict original-model one-site defect energy exchange variance. NOT CLOSED: bulk D_g=0, finite positive DC response, inhomogeneous nonlinear N² Fourier law.
