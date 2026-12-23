# Macroscopic Quantum Optomechanics R7 (cumulative)
11 December 2026 KST. English A4 manuscript, 80 pages, 53 numbered sections. R1--R6 proof and reproduction record retained, R7 extends the model-level theory. No experimental data or publication acceptance asserted.

## Entry points
- `main.pdf` / `main.tex`: current cumulative paper (all source inputs included).
- `r7_extension.tex`: new results and proofs; `r7_blueprint.tex`: design specification, functional control and geometry schematics; `r7_design.json`: pre-calculation design inputs.
- `verify_r7.py`, `r7_results.json`, `r7_results.tex`, `r7_port_optimum.pdf`, `r7_run.log`: executed exact-arithmetic and floating checks, tables, figure.
- `STATUS.txt`: scope, numerical results, limitations and unresolved obligations. `r7_baseline_hashcheck.log` and `r7_inherited_recheck.log` record checks against R6. `r6_*_preserved` are historical records, not the current manifest.

## Reproduce
1. Verify `sha256sum -c SHA256SUMS.txt` before modifying any file.
2. Install the pinned Python packages in `requirements.txt`. Run `python verify_r7.py` from the extracted directory. The script regenerates its R7 output files. Floating differences across systems are expected; exact Fraction bounds are the proof certificates.
3. Reproduce prior revisions using `verify.py`, `interval_verify.py`, and `verify_r2.py` through `verify_r6.py` in a separate copy. All seven prior scripts executed with exit code 0 in this revision.
4. Run `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice (or until cross-references settle). Requires a standard TeX Live installation with TikZ, amsmath, graphicx and the listed preamble packages.

The R7 detection optimizations use an ideal passive two-mode model. The high-occupation cat design does not meet its fidelity/separation target. No full-wave solver, external repository execution or experimental validation occurred. Read STATUS.txt before interpreting any percentage.
