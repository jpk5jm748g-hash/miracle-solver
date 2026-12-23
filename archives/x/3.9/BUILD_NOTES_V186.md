# V186 build and verification notes

- Source base: V185 slim cumulative ZIP, 269 CRC-valid entries.
- Existing cumulative TeX proof modules reused with zero content modification. Only a V186 cover version/date fix and one `\\input` appended to the top-level cumulative source.
- Source-derived constants: V03 `r₂,r₆,H_g`; V179 original physical bulk Drude diagonal.
- New V186 module: 2 pages, independent 18,960 identity/spectral tests.
- A4 final PDF compiled 3 times with `pdflatex -interaction=nonstopmode -halt-on-error`.
- Existing V185 PDF pages 2--523 preserved verbatim at extracted-text level: 522/522 matching.
- Existing old TeX overfull warnings are inherited from the >500-page main. New V186 addition has zero overfull messages in LaTeX log.
- The newest integrated PDF and cumulative source supersede the V185 integrated PDF and V185 top-level source, but historical V185 proof code/appendix retained.
- Not a declaration of fixed-coupling Drude-zero / DC / full Fourier hydrodynamics.
