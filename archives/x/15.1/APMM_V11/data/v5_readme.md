# APMM V5 — Atomically Precise Molecular Manufacturing

27 November 2026 (KST). Cumulative English manuscript by Han Jae Jun, Chungnam National University. Only V5 PDF and TeX are manuscript authority; V1–V4 code/data/proofs remain for reproduction. The V4 ZIP and file manifest were verified before modification.

## Contents
- `APMM_V5.pdf`, `APMM_V5.tex`: A4 portrait cumulative paper.
- `code/`: original V1/V2 electronic, control and verification programs plus V3 `interval_ritz.py`, `strongfield.py`, `nonadiabatic.py`, `nonad_refine.py`, `polyatomic.py`, `escape.py`, `energy_actuator.py`, `check_v3.py`.
- `data/`, `figures/`: executed numerical evidence, interval output, raw matrices, reproducibility logs and figures; `STATUS.md`: exact mathematical/physical interface ledger; `SHA256SUMS`: integrity manifest.

## Reproduction
Check original archive content before regeneration:

```sh
sha256sum -c SHA256SUMS
# macOS: shasum -a 256 -c SHA256SUMS
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# V1 (optional full baseline regeneration)
python code/run.py
python code/capture.py
python code/scale.py
python code/certify.py
# V2 (optional full regeneration)
python code/ecg.py
python code/check_ecg.py
python code/stark.py
python code/chirp.py
python code/refine_grid.py
python code/certify_v2.py
# V3 (requires stored or regenerated V2 data)
python code/interval_ritz.py
python code/strongfield.py
python code/nonadiabatic.py
python code/nonad_refine.py
python code/polyatomic.py
python code/escape.py
python code/energy_actuator.py
python code/check_v3.py
# V4 (requires stored V3 ECG data)
python code/v4_spectral.py
python code/v4_hydrogen_tdse.py
python code/v4_h3_geometry.py
python code/v4_shape_control.py
python code/v4_device_certificate.py
python code/check_v4.py
# V5 (uses inherited ECG basis)
python code/v5_spectral.py
python code/v5_contracts.py
python code/v5_jacobi.py
python code/v5_jacobi_refine.py
python code/v5_jacobi_slow.py
python code/check_v5.py
pdflatex -interaction=nonstopmode -halt-on-error APMM_V5.tex
pdflatex -interaction=nonstopmode -halt-on-error APMM_V5.tex
```

V3 polyatomic.py was augmented after the first path/capture run to report positive and negative work; regenerated H3 results therefore contain additional work fields, while the archived first-run data preserve the original result. `energy_actuator.py` supplies the executed signed-work scan. Floating-point and adaptive selection results may vary in last digits or selected basis with BLAS/platform. The decimal trial parameters and coefficients are recorded; interval evaluation uses explicit Boys-function tails, and its coarse exact-energy lower bound is analytic. It is not a high-precision two-sided ground energy certificate. The 1D soft-Coulomb absorber test is intentionally retained despite nonconvergence. The real 3D molecular continuum, actuator, product measurement and whole-cycle efficiency are not physically certified. See STATUS.md.

## V4 scope
New V4 JSON and logs are the executed evidence. The 3D atom calculation uses a different, prescribed pulse from the molecular pulse and is not H2 ionization. The three-shape calculation is a finite-basis local Hessian, not full association. Exact harmonic transport and exact local Maxwell fields remain models; the interval Floquet proof applies to a bare proton. The adaptive diamond-distance and thermodynamic results are conditional interfaces with no measured device parameters. The five remaining physical handoffs are detailed in STATUS.md.

## V5 scope
All new numerical scripts were executed locally. The Jacobi scripts reuse archived surface NPZ files if present; remove `data/v5_jacobi_surface_*.npz` before running to regenerate all electronic surfaces. The supplied `v5_jacobi_table.tex` is a snapshot of the recorded runs, not regenerated automatically. The interval script checks analytic quadrature bounds; majority policy search uses exact fractions. The full-space survival theorem is a weak-field certificate, not an actual strong-field simulation. The 6400 fs labeled J=0 result is a finite model, not physical yield. Read STATUS.md.
