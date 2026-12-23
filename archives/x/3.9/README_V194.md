# Direct Hamiltonian Thermal Transport — V194 cumulative

Date: **2026-11-22 KST**. Author: **Han Jae Jun**, Chungnam National University.

## Canonical artifacts

- `DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex`: complete cumulative English LaTeX source (includes original 3D Hamiltonian, all retained mathematical sections, and preserved legacy dependencies).
- `DIRECT_HAMILTONIAN_THERMAL_V194_INTEGRATED_20261122.pdf`: **541 A4 pages** of the cumulative manuscript.
- `V194_FINITE_TIME_MORI_DEFECT_AND_RESOLVENT_ENDPOINTS_ADDITION.tex`: full English V194 theorems and proofs.
- `V194_APPENDIX_EXTRACT_20261122.pdf`: last **2 A4 pages** of the integrated manuscript.
- `PROOF_AUDIT_V194_KO.md`, `STATUS_V194.csv`, `V194_VERIFICATION.json`, `verify_v194.py`: audit, proof ledger and standalone independent checks.
- `BUILD_NOTES_V194.md`, `MANIFEST_V194.json`: build, content inventory and hashes.

## Rebuild (from this ZIP alone)

Run in the extracted archive folder:

```bash
python verify_v194.py
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex
pdflatex -interaction=nonstopmode -halt-on-error DIRECT_HAMILTONIAN_THERMAL_V194_CUMULATIVE_SOURCE.tex
```

Three passes refresh historical references and TOC. Earlier V191 pages are embedded via the original immutable two-page PDF to protect mathematical content. Includes required original figure inputs.

## Scientific status

**CLOSED:** true-flow vs mean-force-flow nonzero quadratic curvature; exact finite-time Duhamel-with-energy-cutoff; high/low regulator resolvent identities and high-r positive certificate.

**NOT CLOSED:** actual bulk Drude mass `D_g=0`; strictly positive finite DC conductivity; inhomogeneous nonlinear `N²` Fourier law.

No new Markovian scattering model or unproved transport endpoint is inserted. Previous V193 source theorems are retained verbatim.
