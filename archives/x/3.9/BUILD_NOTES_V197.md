# V197 build and preservation

Source: verified original V196 cumulative ZIP. Only page-one version/title metadata and appended V197 input have changed in the cumulative LaTeX. The previous proof modules, figures, immutable V191 PDF and verification records are retained.

- Three pdflatex passes completed, 550 A4 portrait pages.
- Previous V196 pages 2–547: 546/546 extracted-text matches; cover intentionally updated.
- V197 pages 548–550 rendered and inspected (new content only).
- `verify_v197.py` independent synthetic operator checks passed. Exact count and tolerances recorded in `V197_VERIFICATION.json`.
- ZIP-only independent recompilation report will record actual outcome separately in `V197_REPRODUCIBILITY.json`.

No claim of original bulk Drude-zero, positive finite DC or nonlinear Fourier hydrodynamic solution.

## Independent ZIP-only reproduction

Three completed pdflatex passes from a candidate ZIP alone gave 550/550 matching pages and 550/550 A4 portrait pages; 5,240 independent operator checks reran successfully. The final ZIP differs from that candidate only by the finalized reproduction record, build notes, manifest and hash ledgers.
