# NMQ R09 — 12 December 2026 KST

Single integrated English A4 manuscript and LaTeX; cumulative research package R01–R09, no nested prior ZIP. R09 extends rather than overwrites research evidence. See STATUS.md for precise scope.

## R09 reproduction
From this directory (Python 3, NumPy, SciPy, Matplotlib, ReportLab):

```
python code/r09_pauli.py
python code/r09_dyson.py
python code/r09_bus.py
python code/r09_bus_open.py
python code/r09_figures.py
pdflatex manuscript.tex
pdflatex manuscript.tex
```

`r09_dyson.py` reads the unchanged R08 exact area certificate and data. It uses integer/rational arithmetic for directed certificates; other numerical scripts use ordinary floating-point linear algebra and integration. The SPICE-format netlist is a linearized design artifact and has not been run through a SPICE or electromagnetic solver. New blueprints and prior waveforms are in design/. No real observations are claimed. Historical reproduction information remains in data/r08_readme_snapshot.md and other historical snapshots. Verify the original package using `sha256sum -c SHA256SUMS.txt` before regenerating outputs.
