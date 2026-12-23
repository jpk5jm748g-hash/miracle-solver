# Quantized vortex dynamics V5 (cumulative)

The authority PDF and LaTeX source include V1–V5. Read STATUS.txt first for scope and proof status. All previous raw data, certificate inputs, scripts, and historical outputs are retained, but older main PDFs and TeX files are omitted from this slim archive. The earlier source text is contained in V5. The V4 source archive was the checked baseline; see STATUS.txt for the standalone-PDF hash discrepancy.

## Reproduction

From the extracted directory, using Python 3:

```
sha256sum -c SHA256SUMS.txt
python core_cert_v4.py
python mode_cert_v4.py
python verify_v5.py
```

The first two scripts use stored rational piecewise polynomial inputs, the third uses their exact certified frequency intervals. They use standard-library arithmetic for verification and can take tens of seconds. Compare JSON results and logs with the supplied data. The certificate scripts have optional candidate-generation modes using SciPy; those are unnecessary for the exact recheck. Do not confuse candidate-generation tolerances with the mathematical certificate. Historical SciPy computations use verify.py, verify_v2.py, verify_v3.py; see earlier READMEs and data attribution for interpretation. The raw Minowa data and prior calculations are retained. No new large-scale simulation is reported.

Compile the full manuscript with `pdflatex -interaction=nonstopmode -halt-on-error QUANTUM_VORTEX_V5.tex` twice (requires standard LaTeX packages and included figures). Exact PDF bytes may depend on the TeX engine, clock and fonts. The included PDF is the authority. The SHA-256 manifest covers this archive's files except the manifest itself. The external copy of the manifest is identical to the one in the archive. No GitHub code or data was uploaded for this revision.
