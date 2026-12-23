# RTD R1 — reproduction
26 November 2026 (KST). English A4 manuscript, single integrated paper. All data are numerical and conditional on the explicitly stated model. No fabrication or experimental performance claim is made.

## Reproduce
Python 3.11+; install the dependencies in `requirements.txt` (NumPy, SciPy, Matplotlib, Numba). From this directory:

```sh
python code/transport.py
python code/selfconsistent.py
python code/oscillator.py
python code/em_and_bounds.py
python code/sensitivity.py
python code/harmonics.py
python code/figures.py
python code/verify.py
pdflatex -interaction=nonstopmode -halt-on-error RTD_R1.tex
pdflatex -interaction=nonstopmode -halt-on-error RTD_R1.tex
sha256sum -c SHA256SUMS.txt  # checks the supplied snapshot; recomputation can alter floating point/PDF bytes
```

The main nonlinear circuit uses a fixed-step compiled RK4 integrator. The `rtol` argument in the simulator is used only to select the fixed time step; it is not an adaptive tolerance. The accepted grid results are screened numerical oscillations, not interval proofs of periodic orbits. The EM module solves independent one-dimensional TEM boundary-value problems, not a coupled full-wave antenna. Ring-mode roots are numerical candidates, not a complete spectral census. The blueprint is a conceptual drawing, not GDSII or fabrication-approved data.

`data/verification.json` contains numerical consistency tests, not a proof of the full physical model. `STATUS.md` separates exact mathematical results from unresolved interfaces. The article contains the details and limitations. The `figures/blueprint.pdf` is also provided independently in the archive.
