# ACTIVE QNANO R10 (2026-12-14 KST)

Cumulative English manuscript (82 pages) and R1--R9 retained research material, new exact temporal-mode sorter and finite-round-trip certificates, and original GitHub Meep artifacts. This is a theoretical reduced-model research package, not a fabricated chip or material-specific Maxwell certification.

## Reproduce
- `python verify_r9.py` reproduces R9; compare to `verification_r9.json`.
- `python verify_r10.py` reproduces rational loss, calibration and work bounds and audits all three downloaded artifacts.
- `python exact_sorter_optimum.py` reproduces the directed rational enclosure of the exact matched-sine optimum. No third-party arithmetic package is needed.
- `python ring_sorter_certificate.py` reproduces the exact finite-round-trip example and all 100 control coefficients.
- `python draw_architecture_r10.py` (ReportLab) recreates the 2-page vector reduced-model blueprint.
- `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` three times reproduces the cumulative manuscript. PDF metadata/timestamps may differ across compilations; certificate JSON outputs are deterministic.
- `sha256sum -c SHA256SUMS` checks the files distributed in this package. Verify the outside archive checksum separately.

`github_meep/RUNS.json` records all four attempts, the exact workflow versions, commit and run IDs, artifacts and expirations. The original downloaded artifact ZIPs are retained along with extracted outputs and logs for direct reproducibility. The first installation failure had no artifact; the inherited log excerpt is preserved. GitHub orchestration logs beyond the original available artifacts are not fully duplicated. See STATUS.md for closure scope, assumptions and remaining hardware obligations. No old research ZIP is nested in this archive. No unpublished source was uploaded to public GitHub. All external solver output is a generic dielectric slab benchmark, not the QD--TFLN chip. The latest package is provided locally; no separate cloud upload is claimed.
