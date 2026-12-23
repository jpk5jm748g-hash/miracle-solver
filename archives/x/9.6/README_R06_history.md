# ICO R06 — SLIM CUMULATIVE / 12 December 2026 KST

Latest English manuscript: `ICO_R06.pdf` and `ICO_R06.tex`, containing R01–R06 derivations. No fabricated device and no measured data. Read STATUS.md before using design predictions. R05 geometry remains a preliminary layout, not drill or PCB release.

## Main files
- `optical_blueprint_r05.*`, `optical_layout_r05.dxf`, `optical_coordinates_r05.csv`, `control_blueprint_r05.*`, `gate_angles_r05.csv`, `bom_r05.csv`: prior nominal build basis, retained.
- `qualification_blueprint_r06.{pdf,png,svg}`: added coherent calibration / acquisition isolation fixture; not actual wiring pinout or manufactured PCB.
- `procurement_r06.csv` candidate/specification audit and `qualification_register_r06.csv` unmeasured release gates.
- `loss_frontier_r06.pdf`, `verify_r06.py`, `verification_r06.json`, `verification_r06.log`: new frontier, exact algebra and synthetic tests.
- `replay_R01_R05.log`: independent copy replay. Prior source codes, generated matrices, logs and status history preserved; historical SHA manifest refers to original R05 file names (the previous manuscript has been superseded, not duplicated). No historical ZIP nested.

## Reproduction
Verify delivered archive *before* regeneration. R05 and earlier scripts regenerate outputs and may change binary hashes; use an independent copy if preserving the archive. Standard local Python dependencies in requirements.txt. No specialist external solver execution was required in R06.

    sha256sum -c SHA256SUMS.txt
    export OPENBLAS_NUM_THREADS=1
    python verify.py
    python verify_r02.py
    python verify_r03.py
    python verify_r04.py
    python design_r05.py
    python build_control_r05.py
    python protocol_r05.py mock
    python verify_r06.py
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R06.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R06.tex
    pdflatex -interaction=nonstopmode -halt-on-error ICO_R06.tex

Do not interpret mock or calculated data as experiment. Procurement and metrology release remain open.
