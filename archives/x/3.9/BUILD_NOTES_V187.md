# V187 independently reproducible build

- Base: V186 validated slim ZIP; all older proof modules and figures byte-preserved.
- New module: `V187_ALL_FREQUENCY_REFLECTION_GAUGE_ADDITION.tex` appended after V186.
- Compile: `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V187_CUMULATIVE_SOURCE.tex` three times, from the archive root.
- A4 cumulative PDF: 527 pages; new proof: pages 526--527.
- V186 pages 2--525: all 524 page texts identical. Page 1 version/date changed.
- No new overfull warnings in V187 module (inherited older warnings unchanged).
- Independent verification: `python verify_v187.py` (NumPy/SciPy).
- Not a Drude-zero, finite positive DC, or N^2 nonlinear Fourier proof.
