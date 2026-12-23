# Quantized Vortex V4 cumulative reproducibility package
The cumulative authority is QUANTUM_VORTEX_V4.pdf, and the matching LaTeX source requires the three figure PDFs beside it. V1–V3 sections and previous numerical data are preserved. STATUS.txt is current; STATUS_V2_HISTORICAL.txt and STATUS_V3_HISTORICAL.txt are historical only.

## Reproduce the executed V4 exact certificates
Run from the extracted directory (Python 3 standard library; no third-party dependency for frozen certificates):
```
sha256sum -c SHA256SUMS.txt
python core_cert_v4.py
python mode_cert_v4.py
```
The second command for eigenmodes may take more than a minute on some machines. The JSON files contain exact rational inputs and endpoints; decimal displays are illustrative except explicit outward-rounded manuscript values. Candidate regeneration is optional, requires NumPy/SciPy, and can produce different valid rational certificates:
```
OPENBLAS_NUM_THREADS=1 python core_cert_v4.py --generate 0.025
OPENBLAS_NUM_THREADS=1 python mode_cert_v4.py --generate
```
To audit earlier data use `python audit.py`, `python audit_v2.py`, `python verify_v3.py` (prior dependencies are in VERSIONS.txt). To rebuild: `pdflatex QUANTUM_VORTEX_V4.tex` twice or `latexmk -pdf QUANTUM_VORTEX_V4.tex`. Rebuilding may change hashes. Previous floating-point experiments can be regenerated with verify.py and verify_v2.py; they are not interval certificates. See DATA_ATTRIBUTION.txt for public experiment data provenance. No GitHub workflow was launched for V4; the exact checks were performed locally. No unsupported global closure is claimed.
