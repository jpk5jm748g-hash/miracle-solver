# V182 reproducible build (KST 2026-11-11)

- Base: DIRECT_HAMILTONIAN_THERMAL_V181_SLIM_CUMULATIVE_20261110.zip. All prior theorem modules preserved byte-for-byte.
- New physical theorem module: V182_SIXTH_CHAOS_AND_STRICT_NESTED_CORRECTORS_ADDITION.tex.
- Master: DIRECT_HAMILTONIAN_THERMAL_V182_CUMULATIVE_SOURCE.tex (native A4 LaTeX).
- Recompute: `python verify_v182.py` produces V182_VERIFICATION.json.
- Compile: run `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V182_CUMULATIVE_SOURCE.tex` 3 times (TOC stable).
- The coefficient derivation uses 3V physical quartic edges including both transverse families. It explicitly corrects an initially longitudinal-only exploratory value.
- Only strictly finite-volume residual gains are CLOSED. Infinite-volume Drude, finite positive DC and N² Fourier theorem NOT CLOSED.
