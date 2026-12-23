# Build and verification notes — V181

1. Base file `DIRECT_HAMILTONIAN_THERMAL_V180_SLIM_CUMULATIVE_20261109.zip` integrity checked before extraction.
2. Existing theorem source modules unmodified; cover in cumulative master updated to V181 and new module appended after V180.
3. New symbolically proved rank-four polynomial and full Wick conditional-force covariance, including neighboring-edge cross terms.
4. Run `python verify_v181.py` to regenerate `V181_VERIFICATION.json`.
5. Run `pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V181_CUMULATIVE_SOURCE.tex` four times in a clean extraction for stable table-of-contents and cross references. PDF: 513 A4 pages. Independent clean ZIP extraction and four-pass rebuild gave 513/513 page-text identity.
6. PyMuPDF check: pages 2..510 of V180 and V181 text identical (509/509); pages 511..513 new material.
7. The full Green–Kubo DC endpoint and nonlinear N² Fourier hydrodynamics are not asserted.
