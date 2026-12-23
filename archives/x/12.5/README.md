# Macroscopic quantum optomechanics — R10 cumulative research package (2026-12-13 KST)

The English manuscript `main.pdf` and source `main.tex` incorporate all R1–R9 proof sections and R10. Historical data and scripts are unchanged. R9's abstract, README, STATUS and manifest are preserved separately. No older ZIP is nested.

R10 adds a fixed-source linear permeable-sphere model with exact demagnetization and three-axis magnetic confinement, exact eight-multipole aperture cancellation, rational local stiffness and force bounds, a closed-form echo calibration filter, a correlated uniform magnetic-noise filter, an exact retained spin-triplet quadrupole gate and its severe field requirement, direct optical aperture and thermal photon benchmarks, and a fixed-form-factor Pauli–Fierz norm-resolvent limit. The apparatus is a candidate analytic blueprint, not a fabricated or validated system. The spin moment is an effective calibrated coupling to the transmitted H field in tesla units, not an ab initio local-field calculation.

## Reproduction
1. `sha256sum -c SHA256SUMS.txt` (before regeneration).
2. `python -m pip install -r requirements.txt` if needed.
3. `python verify_r10.py` regenerates `r10_results.json`. It uses exact Fraction enclosures and separately labelled floating calculations. Printed JSON decimals are nearest representations of rational endpoints; the manuscript rounds reported bounds conservatively.
4. Historical verification: `verify.py`, `interval_verify.py`, `verify_r2.py` through `verify_r9.py`; run in a scratch copy because figure/PDF metadata may change. See `r10_inherited_recheck.log` for actual rerun status.
5. `pdflatex -interaction=nonstopmode -halt-on-error main.tex` twice or until references stabilize.

No specialist external solver, GitHub execution, Deepnote, experimental measurements, or independent formal proof checker was used. R10 does not prove a physically realized 99% visibility, general renormalized QED, or 100% apparatus efficiency. The separate reduced-model, material, optical and noise certificates are not asserted to compose into a validated device. See STATUS.txt and the final audit.
