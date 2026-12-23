# TOPO-QPIC R3 SLIM
Cumulative English manuscript (R1 + R2 + R3) with all proofs in one A4 PDF. No separate supplement. Author line retained from R2. Build: run `pdflatex -interaction=nonstopmode -halt-on-error main.tex` three times; `r2_sections.tex` and `r3_sections.tex` are included in the same document. `strip.pdf` and `frontier.pdf` are original R1 figures.

R3 external verification is a textbook dielectric-layer calculation using Arb. Reproduce using `python -m pip install python-flint==0.8.0` and `python arb_reference.py`, or use the exact archived GitHub workflow. The GitHub run is real and successful; source and selected output lines are included. R2 scripts and blocked execution records and the R1 numerical outputs are retained as historical records. Do not infer actual semiconductor process tolerances from the reference model.

`STATUS.md` gives current scope and blockers; `STATUS_R1.md` and `STATUS_R2.md` preserve historical status. `SHA256SUMS.txt` lists all delivered files excluding itself. No paid external runner was selected and no unpublished content was uploaded publicly. No material-specific simulation or physical chip measurement is claimed.
