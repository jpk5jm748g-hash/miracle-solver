# ACTIVE QNANO R3 — cumulative authority
English manuscript, Han Jae Jun / Chungnam National University, 30 November 2026. R1/R2 sections retained, R3 sections 23–27 added. One cumulative manuscript; no separate supplement.

## Reproduce
```sh
sha256sum -c SHA256SUMS
python verify_r3.py > verification_r3.log
python exact_certificate.py > verification_r2_reproduced.log
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
R2/R3 exact certificates use Python standard-library rational arithmetic; R3 also has explicitly labeled floating-point evaluations of closed formulas. Historical R1 benchmark data/code and the unexecuted R2 Deepnote script are retained. `requirements.txt` applies to optional R1/Deepnote numerical checks, not the R2/R3 exact certificates. Check original hashes before regeneration; PDF metadata or Python version may change bytes. See STATUS.md for precise theorem domains and remaining physical obligations.

R3 did not require an external specialized solver. The previous R2 Deepnote run was quota-blocked and no solver output was obtained. No actual chip data was supplied; the representative material architecture is a hypothetical design choice, informed by cited literature. No new experimental or full-device computational performance claims are made.
