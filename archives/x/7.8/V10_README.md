# NFTR V10 cumulative research package — 13 December 2026 KST

- `manuscript.pdf` / `manuscript.tex`: English cumulative manuscript (88 pages); prior extension sources plus V10 section.
- `blueprint_v10.pdf` / `.tex`: updated model-level fixed-bias TPV and thermal-contact interface. Earlier V7--V9 blueprints retained.
- `advance_v10.py`, `v10_math_results.json`: exact rational nonlinear Davies current and tail certificate and surface counterexample.
- `certify_v10_contact.py`, `v10_contact.json`: 4098 energy by 4096 transverse cells, 3000 geometry boxes; fixed-emitter/bias design and thermal-contact enclosure.
- `github_solver/`: prior raw solver artifacts and new workflow/inputs and status ledger. 16-atom SiC slab completed and raw artifact recovered (including UPFs); 12-atom comparison still pending. `parse_surface_v10.py` reproduces static output summary.
- `STATUS.md`, `SHA256SUMS.txt`: scope and integrity. Overall NOT CLOSED.

Reproduction from package directory with Python dependencies in requirements.txt:
```
python advance_v10.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python certify_v10_contact.py 4096 4096
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error blueprint_v10.tex
sha256sum -c SHA256SUMS.txt
```
Re-running code or LaTeX can alter logs/PDF metadata and therefore hashes; verify the distributed snapshot before reproduction. No specialized external solver is run by the local scripts. Solver instructions and prior inputs are retained. The new YAML runs only the generic material slab benchmark, not a private device. No claim of fabrication or unrestricted mathematical closure.
