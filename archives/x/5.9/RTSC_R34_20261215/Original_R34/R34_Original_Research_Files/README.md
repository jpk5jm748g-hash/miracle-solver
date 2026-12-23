# RTSC GTSM R34 — final integrated single research article

Released: 2026-10-13 (KST). Author: Mr.K.

**Only one research paper:** `paper.pdf` (187 pages), including the complete ten-page device-and-circuit atlas as an integral technical appendix, the unchanged user-supplied concept render clearly identified as not fabricated, the R33 exact two-sector magnetic flux minimax theorem, and the R34 strengthened one-sided free-energy–Kubo-curvature theorem. There are 227 unique bibliographic references, all used within the article. No earlier-version research PDF or archive ZIP is contained here.

**Source of authority:** `src/paper.tex` integrates the active R01–R34 scientific sources in one paper; `src/device_circuit_atlas.tex` is a *generated appendix input*, not a separate manuscript or supplement. PDF figures in `figures/` are research illustrations or plots, not old publication versions. Active calculation and assessment data are retained in `results/`. Device specifications are in `docs/` and `cad/`.

## Rebuild and tests

From the extracted archive root, run `bash REPRODUCE.sh` using Python 3 with numpy, scipy, matplotlib, sympy and PyMuPDF (`fitz`), and TeX Live with latexmk/pdflatex and the LaTeX packages imported by the source. The script regenerates the scientific plot/macros, builds the integral atlas, compiles the main paper, and reruns the R34 static and independent mathematical/numerical audits. Fresh selected historical regression results, 23/23 passing, are included in `audit/R34_REGRESSION_SUMMARY.json`, along with the precise scripts and execution caveats.

`SHA256SUMS.txt` lists the SHA-256 checksums for every released member except itself. Check them with `sha256sum -c SHA256SUMS.txt` from the extracted root.

## Detailed audit and epistemic status

Read `R34_SCIENTIFIC_FORMAT_AUDIT.md` for a module-by-module source audit, bibliography and layout integrity checks, proof of the new R34 theorem, rechecked inequalities, residual proof obligations, and scientific status. A full *syntactic/structural inventory* of the manuscript is not a semantic theorem-by-theorem independent referee report. Several model-theoretic statements are established under specified hypotheses; an atomically identified ambient-pressure 300 K bulk Meissner superconductor with zero dc resistance has **not** been unconditionally demonstrated by the released mathematics or apparatus illustration.
