# Direct Hamiltonian Thermal Transport — V207
Han Jae Jun, Chungnam National University · 2026-12-12 KST.

The cumulative English paper has 594 A4 pages. The original V206 body pages 2–588 are text-identical; pages 589–594 contain six new theorems/corollary. The two superseded V206 top-level source/PDF payloads are replaced by their V207 cumulative versions. All other 428 V206 manifest entries remain byte-identical; the V206 manifest and checksum index are retained for historical provenance. No nested old ZIP is included.

## Reproduction
Extract the ZIP into an empty directory; use Python 3 with NumPy and the standard library. Run:

```
python verify_v207.py
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V207_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V207_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V207_CUMULATIVE_SOURCE.tex
```

The script verifies all retained V206 manifest payloads (two superseded payloads are explicitly absent), computes nine exact finite/bulk cases by integer walk counts and rational arithmetic, and performs 314 exact regression checks. The harmonic Neumann tail is explicit. No nonlinear ODE trajectory or full-dimensional Gibbs cubature was executed for these cases; the true interacting bounds follow from analytic inequalities in V207.3–4. V207.1 uses an auxiliary static elliptic operator, not a physical thermostat. The V207.2 and V207.6 general algorithms are proved, not exercised at arbitrary dimension or on a full nonconstant Fourier solution. The immutable V191/V204 PDFs are retained, and original editable V204 material remains unavailable. G1, G2, and nonconstant G3 remain open; the equilibrium constant-profile field path is proved.
