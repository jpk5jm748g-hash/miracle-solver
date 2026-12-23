# ICO R07 — SLIM CUMULATIVE / 13 December 2026 KST

Latest English manuscript `ICO_R07.pdf` (66 pages) and `ICO_R07.tex`, containing R01–R07. No experimental data or fabricated prototype. See STATUS.md for precise proof scopes and open hardware gates.

## R07 additions
- `verify_r07.py`, `verification_r07.json`, `verification_r07.log`: coherent Choi and shared memory checks, erasure stability, exact rational source-depth comparisons, spectral certificate, ideal-mode map.
- `source_blueprint_r07.{pdf,png,svg}`, `source_interface_r07.json`, `source_bank_r07.csv`, `build_source_r07.py`: functional 1550 nm source-bank upgrade; proposed specs only.
- `audit_modes_r07.py`, `mode_audit_mock_r07.json`, `mode_audit_mock_r07.log`: sealed-label offline exact-mode audit, explicitly MOCK replay; not an acquisition driver.
- `qualification_register_r07.csv`: new blank release gates Q11–Q17; retain R06 Q01–Q10.
- `replay_R01_R06_r07.log`: prior verification replay; R06 source derivations incorporated, historical manifest/STATUS/README kept.
- Original R05 nominal optical DXF, coordinates, component BOM, optical and control figures, R06 qualification and procurement remain in the archive. No older ZIP nested.

## Reproduction
Check archive before regenerating outputs. Use a separate working copy to avoid replacing reference hashes.

    sha256sum -c SHA256SUMS.txt
    export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
    python verify.py
    python verify_r02.py
    python verify_r03.py
    python verify_r04.py
    python design_r05.py
    python build_control_r05.py
    python protocol_r05.py mock
    python verify_r06.py
    python verify_r07.py
    python build_source_r07.py
    python audit_modes_r07.py mock
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R07.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R07.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R07.tex

See `requirements.txt`. Source bank is unqualified. Do not energize a physical apparatus on these documents alone. No external professional solver run or fabrication. Historical hash manifests refer to older versions and are not current file manifests.
