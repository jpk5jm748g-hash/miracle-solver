# V183 Build and preservation notes

Date: 2026-11-12, KST. Author: Han Jae Jun, Chungnam National University.

## Mathematical contribution

- Exact original-flow Neumann/Liouville all-chaos trial with geometric residual gap to the *optimized regulated* Green--Kubo response.
- Bilateral Laplace convolution representation and explicit time-window truncation (no thermostat or scattering assumption).
- Exactly even finite-grid trial from a *finite set of original Hamiltonian current time samples*, with a uniform graph-norm discretization bound.
- Explicit N=n^4, r=1/n, M=ceil(n^2 log n), clock S=8 n log n, mesh Delta=1/(M log n) diagonal: observation count O(n^3 log^3 n); its variational residual tends to the *actual* bulk Drude mass D_g.
- Neither D_g=0, a positive finite DC Green--Kubo limit, nor nonuniform N^2 Fourier hydrodynamics is proved.

## Source integrity

- Input: V182 slim cumulative ZIP dated 2026-11-11.
- Original V182 cumulative content is retained verbatim within the new V183 cumulative source.
- PDF: 516 -> 519 pages, all A4 portrait.
- Old mathematical body: pages 2--516, text exactly preserved 515/515; title page updated only. The three new V183 pages are 517--519.
- New module: V183_FINITE_CLOCK_RESOLVENT_CERTIFICATE_ADDITION.tex
- New verifier: verify_v183.py, V183_VERIFICATION.json
- The verifier checks scalar spectral identities, exact Laplace kernel Fourier transforms, Chernoff clock rates, and finite-dimensional Koopman sample identities, *not* the bulk D_g=0 assertion.

- Independent clean extraction recompiles all 519 pages after three `pdflatex` passes (the first two write/settle the historical table of contents); 519/519 extracted page text matches. All 18 existing figure PDFs are retained as required compilation dependencies.
