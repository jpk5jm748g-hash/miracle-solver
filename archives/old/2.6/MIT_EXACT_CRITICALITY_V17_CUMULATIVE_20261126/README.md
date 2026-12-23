# Exact Criticality of Localizable and Stationary Entanglement — V17 cumulative

**Release:** 26 November 2026 (KST).  
**Authority:** `Exact_Criticality_Monitored_Graph_States_V17.tex` / PDF (98 A4 pages).

V17 preserves the V1–V16 theorem bodies and extends the physical Born-purity interface using exact positive Haar two-copy transfer and an all-size path-count lemma. An explicit nonzero interval of inverse-length monitoring p_N=a/N now has exponentially small mean purity and a high-probability positive-order volume law. Fixed positive-rate bulk volume scaling, the positive-order critical point and its critical exponents remain open. See STATUS.md.

## Reproduction

Dependencies: Python 3, NumPy, SciPy, SymPy, Matplotlib, NetworkX, pdfLaTeX, and the packages declared in the source. From the extracted directory:

```bash
sha256sum -c SHA256SUMS.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/verify_mit.py --outdir data
for version in $(seq 2 17); do
    python code/verify_extension_v${version}.py
done
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error Exact_Criticality_Monitored_Graph_States_V17.tex
done
```

The new exact oracle is `data/v17_exact_certificates.json`. The current run freshly executed V15–V17; the V16 archive supplies the prior V1–V16 regression logs, not fresh executions of V1–V14. The predecessor manifest was independently verified. The PDF includes all theorem proofs, and the exact finite tests supplement rather than substitute for the all-size analytic proof. Historical validation logs are retained, but no historical manuscript PDF is duplicated in this archive.
