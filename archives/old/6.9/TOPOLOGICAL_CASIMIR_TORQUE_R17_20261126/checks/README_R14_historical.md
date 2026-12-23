# Topological Casimir Torque — R14 cumulative research package

**Version:** R14, 2026-11-24 (KST)  
**Author:** Han Jae Jun — Chungnam National University, Daejeon, Republic of Korea.

## Deliverables

- `topological_casimir_torque_r14_cumulative.pdf` — 69-page A4 English cumulative manuscript covering R1–R14.
- `tex/topological_casimir_torque_r14_cumulative.tex` — matching **single-file** cumulative LaTeX source; retains the bibliography and all prior content.
- `src/r14_spherical_resolvent_certificate.py` — exact-rational certificate of the enlarged all-orders static Maxwell `L^-3` coefficient sign rectangle (0.033, inclusive).
- `src/r14_periodic_born_finite_L.py` — exact-rational cubic lattice and finite-L static second-Born proof (260 µm and above).
- `src/r14_spherical_schur_matrix_check.py` — separate finite-dimensional numerical algebra check, not a continuum T-matrix solve.
- `src/r14_figures.py` — source for two new captioned plots, `figures/fig16...` and `figures/fig17...`.
- `results/r14_*.json` — actual reproduced data; `checks/STATUS.md` — precise verified/remaining theorem interface ledger.
- `checks/R13_ARCHIVAL_STATUS.md` — original R13 status preserved for cumulative provenance.
- Historical R1–R13 code, figures, data and checks are included. Obsolete R13 final PDF and superseded TeX are omitted as part of slimming.

## Reproduce in the package directory

```bash
python src/r13_allorders_periodic_sign.py
python src/r14_spherical_resolvent_certificate.py
python src/r14_periodic_born_finite_L.py
python src/r14_spherical_schur_matrix_check.py
python src/r14_figures.py
(cd tex && latexmk -pdf -interaction=nonstopmode -halt-on-error topological_casimir_torque_r14_cumulative.tex)
```

`fractions.Fraction` controls all critical proof signs. The numerical matrix check and figures require NumPy/Matplotlib. The manuscript compiles using an ordinary TeX Live installation with AMS math, `microtype`, `hyperref`, and figure support.

## Research scope

A passive, causal Lorentz dielectric tensor is specified in the main document. In the exactly defined mean-zero `T^3` electrostatic ensemble, R14 proves the all-orders coefficient's negative sign throughout independent contrasts `0<chi_A,chi_B<=0.033`, and a separate exact finite-period sign of the *static second-Born* difference for `L>=260 um`. **It does not certify the sign of the full finite-period all-orders torque difference, an experimental signal, or a 3D finite-element T-matrix field solve.**

See `checks/STATUS.md` for every local proof/verifier handoff and the remaining exact tasks.
