# ICO R08 — SLIM CUMULATIVE / 14 December 2026 KST

Latest English manuscript `ICO_R08.pdf` (72 pages, A4) and `ICO_R08.tex`, cumulative R01--R08. Prototype NOT FABRICATED / NOT MEASURED. See STATUS.md for proof scopes and release gates. The R08 supplemental section source is also retained as `r08_section.tex`; the manuscript contains that section inline, with no duplicate compilation required.

## New artifacts
- `verify_r08.py`, `verification_r08.json`, `verification_r08.log`, `source_frontier_r08.csv`: exact rational global certificates across 9 source-bank cases. The JSON carries exact fraction strings for objective bounds; the CSV carries rounded display values.
- `hardware_r08.py`, `hardware_r08.json`, `hardware_r08.log`, `resource_ledger_r08.csv`: HBT calibration design, adjacent integer test, source resource and buffer predictions. No measurements.
- `source_qualification_r08.{pdf,png,svg}`, `build_r08_blueprint.py`, `source_interface_r08.json`: revised 1550 nm functional blueprint with mutually exclusive task and HBT calibration. Not a rated wiring or machining drawing.
- `qualification_register_r08.csv`: new open gates Q18--Q23. Earlier registers Q01--Q17 retained.
- `replay_R01_R07_r08.log`, `incoming_R07_hashcheck_r08.log`, `preservation_r08.json`: independent replay and byte preservation audit.

## Reproduction
Check the archive before regenerating files. Work in a separate copy to keep the reference hashes intact.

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
    python verify_r08.py
    python hardware_r08.py
    python build_r08_blueprint.py
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R08.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R08.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R08.tex

See requirements.txt. No professional solver required for the exact rational calculations. No GitHub or Deepnote execution in R08. No measurement data, no construction approval. Historical manifests refer to their old snapshots, not to the new file set. The cumulative package preserves prior original matrices, logs, code and drawings rather than nesting old ZIPs or duplicating superseded manuscript editions.
