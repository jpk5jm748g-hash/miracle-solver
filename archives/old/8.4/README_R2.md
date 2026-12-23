# TOPO-QPIC R2 — cumulative slim package

English A4 paper, author Han Jae Jun, Chungnam National University. R2 adds ten explicit theorems to the original R1 text. Global physical status remains NOT CLOSED.

- `main.pdf`: latest cumulative authority (25 pages at packaging).
- `main.tex`, `r2_sections.tex`: complete LaTeX source; `strip.pdf`, `frontier.pdf` are R1 figures required by the source. Run `pdflatex main.tex` three times to rebuild.
- `verify_R1.py`, `verification_R1.json`, `verification_R1.log`, `STATUS_R1.md`, `README_R1.md`: retained R1 historical calculation and metadata. The script's JSON output path was renamed to avoid confusion with R2. It was not rerun.
- `deepnote_R2.py`, `deepnote_vector_R2.py`: exact Deepnote code block bytes. The provider rejected the R2 run because the simultaneous running-project quota was exceeded. Execute these blocks in the indicated Deepnote notebook only when a slot is available. They test finite and stratified references, not 3D full-wave physical chip certification.
- `DEEPNOTE_RUN.json`: provider response, block IDs, source hashes and notebook URL. No R2 solver outputs exist.
- `STATUS.md`: theorem-level proof and physical closure ledger. `SHA256SUMS.txt`: integrity manifest.

The mathematical claims depend on their explicit hypotheses; material-specific tests and actual fabrication/physical conditions are not assumed. No empirical measurements are included. Literature priority is not established. The existing R1 references have not all been independently reaudited.
