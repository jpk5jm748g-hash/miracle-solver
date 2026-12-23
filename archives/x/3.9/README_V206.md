# Direct Hamiltonian Thermal Transport — V206
English cumulative manuscript, Han Jae Jun, Chungnam National University.

The V205 source body is retained, including the immutable V191/V204 proof PDFs. V206 adds four pages (585–588), five proved local theorems/corollaries, exact rational Gaussian reweighting certificates at two genuine 27-site anharmonic lattices, and a general certified Gibbs integration implementation. The three original infinite-volume/infrared/hydrodynamic targets remain NOT CLOSED. The original V204 editable source and code remain unavailable as documented by V205.

## Reproduction
Extract this archive. Run:
```
python verify_v205.py
python verify_v206.py
python v206_certified_integrals.py
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V206_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V206_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V206_CUMULATIVE_SOURCE.tex
```
The first pass has unsettled cross-references and pagination. The final integrated PDF has 588 A4 pages; prior body pages 2–584 match the uploaded authority text. Verification reports contain exact rational bounds, not floating-point confidence estimates. The general cubature code has exponential cost in dimension; its included smoke test is 1D, not a high-dimensional integral evaluation. No external professional solver, no physical experiment, no claim of the full Fourier theorem.
