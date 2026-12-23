# Quantum vortex dynamics V8 (cumulative)

Read STATUS.txt first. The V8 PDF and TeX are the cumulative authority. Historical main PDFs and TeX are omitted from the slim package; earlier data, verifier sources, logs, statuses and the V7 historical manifest are retained. The historical manifest references prior-version files and is not the current archive manifest.

## Reproduce

```sh
sha256sum -c SHA256SUMS.txt
python overlap_v6.py
python verify_v8.py
pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V8.tex
pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V8.tex
```

The frozen V6 overlap certificate is exact rational arithmetic and was rerun with byte-identical JSON. V8 verifies rational inequalities for the fixed axial wavenumber and leading flux coefficient; its nine FFT collocation calculations are ordinary floating-point illustrations of the analytic stationary existence theorem. Recompilation can change PDF bytes. No external specialized solver or independent proof-assistant verification was used. No publication or priority claim is made.
