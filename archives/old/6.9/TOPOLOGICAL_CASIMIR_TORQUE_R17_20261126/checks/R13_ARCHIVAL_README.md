# Topological Casimir Torque — R13 cumulative source release

Date: 2026-11-21 (KST) | Author: Han Jae Jun, Chungnam National University

This is the **single cumulative R1–R13 authority manuscript**, not an isolated draft. It preserves prior analytic material, code, figures, and verification records, and adds an exact-rational all-orders sign certificate for the leading cubic-periodic-image torque correction in a continuous independent contrast rectangle `0<chi_A,chi_B<=0.005`.

## Files

- `topological_casimir_torque_r13_cumulative.pdf` — complete English 63-page A4 journal-style manuscript.
- `tex/topological_casimir_torque_r13_cumulative.tex` — one complete compilable LaTeX source (all proofs and references).
- `src/r13_allorders_periodic_sign.py` — exact fractional certificate, no external numerical data.
- `src/r13_schur_matrix_check.py` — independent synthetic operator-algebra derivative check.
- `src/r13_certificate_plot.py` and `figures/fig15_r13_schur_margin.pdf` — reproducible proof-margin figure.
- `results/r13_exact_allorders_sign.json`, `results/r13_schur_matrix_check.json` — actual computer outputs.
- `checks/STATUS.md`, `checks/r13_exact_rational.log`, `checks/r13_pdf_validation.json` — proof scope and build audit.
- The preceding R1–R12 Python source, calculation outputs, figure sources, proof logs, and earlier checks remain included to preserve cumulative provenance.

## Rebuild

From this directory:

```bash
python src/r13_allorders_periodic_sign.py
python src/r13_schur_matrix_check.py
python src/r12_finite_thickness_sign.py
python src/r13_certificate_plot.py
cd tex
latexmk -pdf -interaction=nonstopmode -halt-on-error topological_casimir_torque_r13_cumulative.tex
```

The new exact certificate has no dependency beyond Python's standard library. The diagnostic matrix and plotting scripts require NumPy and Matplotlib. The cumulative prior scripts may require SciPy / mpmath. The PDF build requires LaTeX plus the packages declared in the main TeX file.

## Central R13 result

In the specified 3D finite-thickness Möbius ribbon / anisotropic sphere at 300 K, 2 micrometres center separation, with passive Lorentz dielectric tensors:

`Q'_plus(0) < -(chi_A chi_B V_A V_B)/(650 um^3) < 0`, for **every** `0<chi_A,chi_B<=1/200`, and `Q'_minus=-Q'_plus`.

The exact large-period correction is `tau_L-tau_infinity=(k_B T)/(6 L^3) Q'(0)+O(L^-5)`; the sign statement concerns the leading coefficient at large L. The new certificate does not extend to chi=0.020 or provide a finite-L threshold or measured signal.

For precise proof status and limitations see `checks/STATUS.md`.
