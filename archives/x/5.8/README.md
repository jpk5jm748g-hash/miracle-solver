# HPQM R008 — SLIM CUMULATIVE (2026-12-12 KST)

Start with `main.pdf` (51 A4 pages) and `main.tex`. All R007 research payloads remain byte-identical, apart from the updated cumulative manuscript and administrative files. Previous manifest/status retained as snapshots. The original four-geometry concept blueprint (`r006_blueprint.pdf`, `.svg`) remains included; not a fabrication drawing or rated pressure cell.

## New verified results
- R007's four-candidate 200 GPa Na variable-cell relaxation is now complete. Both recovered complex-phase original artifacts are included. `r008_na_audit.py` recomputes the exact printed-XML enthalpy comparisons and nominal sampled gaps.
- New GitHub run 48934161864: 8/8 100 Ry fixed-cell SCF calculations completed across four relaxed candidate geometries. Original output/input/XML artifacts, exact workflow YAML and run metadata included. 90-day retention confirmed (2027-03-12). This is a resolution diagnostic, not a physical global phase certificate.
- `r008_pairing_tail.py --verify` rechecks the integer factors and vectors in `r008_pairing_tail.json` against actual stored R006 Al printed spectral modes, plus exact infinite Matsubara tail and cross-block bounds. Eight decisions (two negative directions, six positive comparison factors) passed. No floating-point eigensolver or Cholesky is invoked in verification mode. At least one reference-model crossing exists in (2.175, 2.190) K; compressed-model normal-state linear stability holds for all T >= 2 K. This is the specified isotropic discrete spectral model, not a physical bulk Tc or uniqueness theorem.
- `r008_spectral_transport.py` recomputes exact sufficient spectral perturbation budgets; no actual continuum spectral error is claimed.

## Reproduction
From this directory (Python 3 with NumPy):
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python r008_pairing_tail.py --verify
python r008_spectral_transport.py
python r008_na_audit.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
The scripts that recompute JSONs may reproduce identical data; run in a separate working copy if preserving the original manifest is required. Historical scripts and original raw solver artifacts are retained. New GitHub workflow is `qe-na-relaxed-resolution.yml`; its Git blob SHA is recorded and verified. Original solver output/input/XML files are in their respective downloaded ZIPs; full GitHub orchestration logs and pseudopotential binaries are not copied. Their run references and pseudopotential digests are retained. No private manuscript published, no Deepnote or paid solver used. No new experiment or hardware qualification.

## Outstanding physical obligations
Actual all-electron/DFT/IFC error bounds, complete crystal/composition search, complete anharmonic nuclear free energies, measured continuous spectral error and first-principles Coulomb treatment, real defect-resolved recovery lifetimes, material-specific apparatus fracture/stress qualification. Overall: NOT CLOSED.

## R009 (2026-12-13 KST)
- `r009_robust_pairing.py --verify`: rechecks 24 stored exact positive-vector and infinite-tail certificates. The scope is the convex hull of the literal discrete Al spectra at each lattice, not physical Tc.
- `r009_resolution_conflict.py --verify`: reproduces the opposing strict threshold signs at 2.175 K for the dense-k=16 and 24 q=4 spectra.
- `r009_frozen_nuclear.py` and `r009_frozen_thermal.py`: exact interval/LDL and full-tail bounds on a finite-domain Dirichlet piecewise-linear model of the seven 70 Ry frozen displacements at each lattice; the artificial boundary and interpolation are not physical claims.
- `r009_na_robust.py`: computes 27 independent frozen-cell resolution comparisons from exact printed XML inputs.
- Execute from this directory with Python 3 and NumPy installed (`OPENBLAS_NUM_THREADS=1` recommended); SciPy is needed for some retained earlier scripts. Build the cumulative manuscript with `pdflatex main.tex` twice. The two new YAML files are the exact public GitHub committed workflow sources; see `r009_provenance.json` for run IDs and status. Both external runs are pending at the recorded snapshot and no new solver outputs are represented as available. The original apparatus concept remains unqualified for fabrication.
