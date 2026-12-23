# V193 reproducibility and provenance

- KST date 2026-11-20. Author Han Jae Jun (Chungnam National University).
- Source: V192 slim cumulative ZIP extracted intact, with new V193 source appended; unchanged original Hamiltonian. Original V191 immutable two-page PDF and earlier modules retained.
- Compiled using pdflatex four passes for stable cross-references; 539 A4 pages, V193 appendix final two. V192 original pages 2–537 preserved, page 1 metadata changed.
- Strict one-site Mori/Liouville coupling measured by algebraic Wick norm; no claims of physical random collisions or spectral decay.
- Verify `python verify_v193.py` in extracted package.
- For reproducible source compile from package `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V193_CUMULATIVE_SOURCE.tex` at least three times.
- ZIP contains 18 original referenced figure PDFs, V191 source-availability note, V192 prior source modules and current cumulative PDF.
- Historical V191 original standalone editable LaTeX not claimed; the immutable PDF is kept and V191 reconstructed editable module retained.
- Drude zero, positive DC, nonlinear Fourier still not proved.
