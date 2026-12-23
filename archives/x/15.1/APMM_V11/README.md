# APMM V11 — Atomically Precise Molecular Manufacturing via Four-Geometry Quantum Control

Cumulative 86-page English manuscript and 4 additional concept blueprint sheets (13 Dec 2026 KST). V10 80-page PDF and all 7 prior blueprint sheets and source files retained. Previous ZIPs are not nested. The V11 section is integrated into APMM_V11.tex by input of v11_addendum.tex. See STATUS.md for scope and unresolved gates. No fabrication release.

## Reproduction
Use Python 3 with NumPy, SciPy, SymPy, mpmath and ReportLab; versions for new numerical run are in data/v11_interfaces.json. Run from this directory:
```
python code/v11_fragment.py
python code/v11_field2d.py
python code/v11_collisions.py
python code/v11_interfaces.py
python code/v11_neutral.py
python design/v11/qualification_controller.py
python code/v11_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V11.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V11.tex
```
V10 reproduction instructions retained as data/v10_readme.md. All original V10 files except the root README, STATUS and checksum manifest (preserved under data/) remain at their original paths. New results and logs are in data/v11_*.json and *.log. The preliminary fragment derivation is kept under v11_fragment_initial.*; final no-monotonicity proof is v11_fragment.py. V11 data are exact rational outputs or clearly labeled floating point, not measurements. Historical external solver outputs are inherited; no new external run was used. Do not treat the collision and synthetic kinetics as one calibrated joint model.

To check the released archive contents: `sha256sum -c SHA256SUMS`. Running scripts may change float outputs, logs, or PDF metadata; check checksums before rerunning. Prior authoring material is included without nested ZIPs.
