# V203 build and preservation

V202 base archive CRC and SHA-256 verified. The new cumulative source retains the previous body verbatim, except three cover/metadata replacements and the appended V203 input. Local pdflatex passes yielded 569, 576, 576 pages as cross-references stabilized. The original V202 body pp. 2–572 matches the new text exactly (571/571 pages). All pages A4 portrait; new four pages rendered with MuPDF and inspected. No new-module overfull box reported. Existing earlier-module warnings retained without editing old text. Local integer/Fraction checks: 40,704 PASS. Independent ZIP-only compilation is recorded in V203_REPRODUCIBILITY.json.

## Independent ZIP-only reproduction
Three pdflatex passes succeeded after extracting the candidate archive into a separate directory (569, 576, 576 pages). All 576 page texts and dimensions matched the authority PDF; all 571 prior-body page texts matched V202. The separately rerun exact-check JSON was byte-identical. Only the build and reproduction records and their checksums are updated after this comparison.
