# R07 build / verification

- R06 CRC and 102 manifest entries checked; 97 unchanged payload entries, 3 exact historical README/STATUS/BUILD copies, 2 superseded cumulative manuscript files. Standalone R06 PDF had different bytes from its ZIP PDF but identical extracted text; ZIP manuscript is authoritative.
- Two successful `pdflatex -interaction=nonstopmode -halt-on-error APV_GTSM_R07.tex` passes. Final page count 46, A4. No undefined references or overfull boxes in second pass. Rendered new section and ledger with Poppler, inspected page montage. Original device blueprint retained without new fabrication claim.
- `python code/r07_local.py`: SHA-256 and CRC of both recovered artifacts, exact 192 Schur regressions, 343 moment regressions, 8 ratio corners and all reported analytical arithmetic. New external script syntax checked and script/workflow Git blob hashes matched. `python code/r06_ring_certificate.py --verify`: previous six global rational brackets rechecked.
- R07 solver run observed in progress, no returned results used. R06 small completed and large cancelled, original artifact outputs both retained. No external solver was substituted by local arithmetic.
