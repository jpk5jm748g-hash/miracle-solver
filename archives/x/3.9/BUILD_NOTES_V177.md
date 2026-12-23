# V177 build and reproducibility record

- KST date: 2026-11-06.
- Source: V176 current slim ZIP, verified unique path + SHA-256 per included manifest before edits.
- Retain original 3D pinned quartic H, T³/Möbius reflected graphs and energy-current normalization.
- Proved: V177.1 infrared-free one-sided physical Drude confidence upper, V177.2 polylog-sample asymptotic consistency, V177.3 original-Hamiltonian ODE Grönwall and current-observable error, V177.4 aggregate simulation handoff.
- Derivations are in `V177_ONE_SIDED_DRUDE_MOM_AND_CERTIFIED_FLOW_ADDITION.tex`; no new physical noise.
- Numerical check `verify_v177.py`: 571 PASS, including actual 3D original periodic Hamiltonian at finite N=3; spectral toy nonzero D=0.23 is not interpreted as actual interacting bulk limit.
- Cumulative 502-page PDF, original V176 pages 2..499 unchanged as extracted PDF text; page 1 title updated; new pages 500..502.
- All V177 pages rendered at 145 dpi and visually inspected.
- Definite not-closed: D_g=0, W_g(0+) in (0,infinity), nonuniform-Gibbs N² Fourier hydrodynamics.
- Partial symbolic-only interfaces: effective constants in epsilon_Y,n, independently certified Gibbs samplers, continuous-trajectory validation.
- Package includes only current PDF and current proof extract; prior PDF artifacts/caches removed, research source fragments and figure PDFs retained.
- Independent archive recompile: extracted V177 slim ZIP into a clean separate directory; three `pdflatex` passes produced 502 pages and **502/502 PDF-extracted text pages identical** to the packaged master PDF.
- V176→V177 preservation: 498/499 historic PDF text pages exactly matched (only updated front page differs); 500–502 are the V177 proof appendix.
