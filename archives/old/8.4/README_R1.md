# Topological Quantum Photonic Integrated Circuits — R1

27 November 2026. English research manuscript, reference-model calculations and reproducibility package.

## Reproduce

From this directory, using Python 3 and a TeX Live installation:

```sh
python -m pip install -r requirements.txt
python verify.py > verification.log
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
sha256sum -c SHA256SUMS.txt
```

SHA256SUMS verifies the delivered snapshots before rebuilding. Exact PDF bytes may change on recompilation due to creation timestamps and TeX/graphics versions. Verify the checksums before regenerating. The numerical tests use floating point, not interval arithmetic. `verification.json` records the complete test output. `strip.pdf` and `frontier.pdf` are figures included in the manuscript and required for LaTeX recompilation.

## Scope

The mathematical results cover the explicitly defined periodic Maxwell model, lattice models, passive vacuum-environment quantum channel and specified perturbation classes. No physical foundry geometry or material database was provided. No full-vector electromagnetic solver, wafer data, or experiment was performed. The global semiconductor-device objective is NOT CLOSED. The package documents existing literature separately from the integrated derivations; research priority is unverified.
