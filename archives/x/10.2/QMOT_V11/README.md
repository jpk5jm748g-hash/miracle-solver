# QMOT V11 — cumulative research package
Date: 2026-12-12 KST. Author attribution preserved from V10.

The English A4 manuscript retains all previous sections and adds V11 inverse-resource theorems, revised geometry, reduced field solutions, thermal pulse feasibility and a finite-time Gaussian quantum-channel simulation. This is not a fabrication release or a resolution of the general bosonic thermal channel capacity problem.

## Reproduce V11
Run from this directory:

```
python code/blueprint_v11.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/fields_v11.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python code/verify_v11.py
python code/certify_v11.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
sha256sum -c SHA256SUMS.txt
```

See `requirements-v11.txt` for local environment and previous version requirements for earlier programs. Running the scripts rewrites generated outputs and may change byte-level PDF/numerical logs. The manifest verifies the distributed snapshot, not arbitrary future execution outputs. `fields_v11.py` imports the preserved V10 field discretization and changes its globals only inside the V11 process. Solver data under `data/github_v11/` contain original unpacked artifact files from both attempts, including the failed attempt, original artifact ZIP digests and log excerpts. Exact workflow revisions are under `code/`. All four original artifact ZIP checksums matched the upload records. Public benchmarks are not full device simulations. The uploaded artifacts set 90-day retention; repository-level default settings were not changed. Full runner installation logs are not included. Raw pulse output is `data/pulse_waveform_v11.csv`. 

## Status
See `STATUS.txt` and `data/channel_certificate_v11.json` for scope and exact fixed-decimal rate certificate. V10 and earlier proof/data/code files remain in the archive, excluding redundant older manuscript PDFs. No nested prior research ZIP. V11 uses a new screening candidate, not a claim of device completion. General bosonic thermal capacity, arbitrary broadband Pareto attainment, arbitrary damped multi-pump optimum, actual layout full-wave extraction, calibrated cryogenic material/heat capacitance and physical certification remain open.
