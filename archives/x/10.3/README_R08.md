# QOT–GTSM R08 slim cumulative package
English cumulative single-paper manuscript, 2026-12-12 KST. R01–R08 sources and certificates; no old ZIP nested. Effective-model research, not a fabricated device or accepted journal publication.

- manuscript.pdf / manuscript.tex and r02_extensions.tex through r08_extensions.tex: full cumulative English paper.
- blueprint_r06.pdf, blueprint_r07.pdf, blueprint_r08.pdf and their Python generators: circuit and thermal specifications, NOT CAD masks.
- verify.py, verify_r02.py through verify_r08.py, verify_r08_aux.py: local exact certificates and explicitly labeled engineering calculations.
- results.json, results_r02.json through results_r08.json, results_r08_warm.json, results_r08_aux.json: outputs.
- STATUS.md, historical STATUS_R*.md, DEVICE_ACCEPTANCE.md, VERIFICATION.log and historical verification logs, SHA256SUMS.txt.

Reproduction (Python 3.13.5, SymPy 1.14.0, NumPy/SciPy/Matplotlib as in earlier verifiers):
```
sha256sum -c SHA256SUMS.txt
# In a scratch copy, so regenerated figures do not alter original archive hashes:
python verify.py
python verify_r02.py
python verify_r03.py
python verify_r04.py
python verify_r05.py
python verify_r06.py
python verify_r07.py
python verify_r08.py
python verify_r08.py --warm
python verify_r08_aux.py
python blueprint_r08.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
If cross-reference warnings persist, compile once more. PDF bytes may differ across toolchains/timestamps; JSON certificates reproduced byte-for-byte in the present environment. All previous model proofs and scope limitations retained. No GitHub execution, specialized external solver, measurement or physical device simulation claimed. See STATUS.md for open obligations.
