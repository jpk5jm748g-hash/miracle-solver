# ACTIVE QNANO R7 — cumulative package

Open manuscript.pdf (English, 66 A4 pages); manuscript.tex is self-contained with included figure PDFs. New R7 text also available in r7_sections.tex (already incorporated, do not include a second time). Historical R1–R6 sources and verification records retained from the verified R6 archive. No nested historical ZIPs.

Reproduce R7 numerical certificate with Python 3: `python verify_r7.py > check.json`; compare to verification_r7.json. Requires only standard library; r7_witness.json is the fixed integer witness. No external solver needed. `draw_architecture.py` regenerates the functional diagram using matplotlib; see architecture_r7.pdf and .svg. To rebuild manuscript: run pdfLaTeX three times in the package directory. See STATUS.md for exact domain, data gaps and limitations. Verify files with `sha256sum -c SHA256SUMS` (before creating additional files).

All scientific parameters of synthetic examples are identified as such. The complete physical platform is not certified. No claim of publication priority or 100% real-hardware fidelity/efficiency.
