# V178 build and reproducibility notes

Date: 2026-11-06 KST. Source: validated V177 slim cumulative ZIP.

New section: exact Wick-Hermite low-chaos Ward hierarchy, forced third-chaos necessity theorem for all odd Gibbs L² invariant observables, and weighted solenoidal strain identity on an explicit regularity domain.

Build command: from root of this ZIP, `pdflatex -interaction=nonstopmode -halt-on-error -jobname DIRECT_HAMILTONIAN_THERMAL_V178_INTEGRATED_20261106 DIRECT_HAMILTONIAN_THERMAL_V178_CUMULATIVE_SOURCE.tex` (run three passes on a clean extraction to stabilize the long table of contents and cross-references).

Check: `python verify_v178.py` (requires SymPy); expected `V178 exact symbolic: 17 PASS`.

Original fixed-g D_g=0 is NOT CLOSED; a finite-volume third-chaos necessity condition is not a bulk small-frequency decay theorem.

Independent ZIP extraction/recompilation check: 504/504 PDF page texts matched after the third clean build pass. Original V177 body pages 2–14 and 23–502 (493 pages) remained text-identical; pages 15–22 reflect updated contents references.
