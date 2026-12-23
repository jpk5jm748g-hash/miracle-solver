# NFTR V11 cumulative research package — 14 December 2026 KST

- `manuscript.pdf` / `manuscript.tex`: English cumulative manuscript (95 pages), earlier extensions plus `v11_extension.tex`.
- `blueprint_v11.pdf` / `.tex`: reduced-model thermal-gap interface and shared tolerance budget. Earlier blueprints retained. Not a fabrication release.
- `advance_v11.py`, `v11_results.json`: exact rational transport endpoints, completed static slab comparison, and coupled equilibrium certificate. `v11_run.log` records the local execution. No external solver is run by the script.
- `github_solver/`: all previously recovered raw evidence plus newly recovered 12-atom slab archive and corrected/failed Gamma DFPT workflows. See V11 execution ledger. The Gamma run was still in progress at the final status check; no dynamical results inferred.
- `STATUS.md`, `SHA256SUMS.txt`: scope and integrity. V10 snapshot verified before updates; original V10 metadata preserved. Overall NOT CLOSED.

Reproduction from package directory (prior dependencies listed in requirements.txt):
```
sha256sum -c SHA256SUMS.txt
python advance_v11.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error blueprint_v11.tex
```
Verify the distributed snapshot before reproducing, as re-running code or LaTeX can change generated hashes. Use the archived GitHub workflow for specialized QE slab calculations. Only generic material benchmark inputs were submitted publicly. Previous raw output ZIPs and prior proofs are retained; earlier full cumulative ZIPs are not nested. The theoretical reduced design is not a validated 3D device.
