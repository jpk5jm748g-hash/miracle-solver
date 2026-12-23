# V201 build and preservation

V200 source ZIP verified SHA-256 against previous digest. Unpacked original and changed only cover metadata and appended V201 input. Three initial pdflatex passes followed by two passes after adding exact Gaussian norm table and explicit bulk Wick-norm lower bound. Result: 567 A4 portrait pages, previous body pages 2–561 exact extracted-text match (560/560). Rendered all six new pages; inspected montage and updated table/proof pages. No overfull hbox in the V201 module; inherited old manuscript warnings are not corrected. The new appendix contains pages 562–567. The original cumulative body was not independently re-proved or globally visually redesigned.

Exact integer/rational verification: 1,248,597 checks, chiefly monomial-degree/coefficient checks; independent edge/vertex full inventories, finite-graph pure Gaussian norms, Gram algebra, union graph bounds. No actual high-order position Gibbs integration or dynamical limit calculation. No external solver or Deepnote was necessary. Independent ZIP-only verification is recorded in V201_REPRODUCIBILITY.json.

## Independent ZIP-only reproduction
Three pdflatex passes completed from an independent candidate ZIP extraction. All 567/567 page texts and A4 dimensions matched; the integer/rational verification JSON was byte-identical. Final ZIP rebuild updates only verification/build records and manifest/checksum entries; manuscript and code payload are identical.
