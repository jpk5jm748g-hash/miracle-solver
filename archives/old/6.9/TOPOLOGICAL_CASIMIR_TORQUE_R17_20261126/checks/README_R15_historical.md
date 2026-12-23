# Topological Casimir Torque — R15 cumulative research package

**Version:** R15, 2026-11-25 KST. **Author:** Han Jae Jun, Chungnam National University.

## Authority and reproduction

- `topological_casimir_torque_r15_cumulative.pdf`: matching 76-page A4 portrait English manuscript; R1–R14 retained and R15 appended.
- `tex/topological_casimir_torque_r15_cumulative.tex`: single cumulative TeX source, with 18 captioned figures in `figures/`.
- `src/r15_finite_cell_allorders.py`: exact Fraction comparison for the complete finite-period thermal torque difference, using R14's coefficient and lattice lemmas.
- `src/r15_interval_geometry.py`: directed binary64 interval operations, Machin and Taylor bounds, actual ribbon/sphere parametrizations and Yukawa kernel enclosures.
- `src/r15_continuum_enclosure.py`: independent actual-domain all-order torque and spectral enclosure; three physical meshes, modes 0–10, finite Fourier-volume response trials, bounded unresolved self response, complete frequency tails. `results/r15_continuum_enclosure.json` contains every evaluated mode's bounds, all compact round-trip eigenvalue intervals, omitted eigenvalue ceilings, and full volume-T spectral inclusions.
- `checks/STATUS.md`: exact theorem ledger and numerical limitations. Historical code, numerical evidence and checks are included; redundant superseded final PDFs, superseded TeX and large contact sheets are omitted.

Run from the package directory, with Python 3, NumPy and a standard IEEE-754 round-to-nearest binary64 environment (no unsafe fast-math). The ordinary matrix arithmetic error bounds assume correctly rounded elementary operations; sampled Fourier factors are treated as exact stored trial entries and their continuum error is separately bounded. The full calculation can use a few hundred MB of memory.

```bash
python src/r14_spherical_resolvent_certificate.py
python src/r14_periodic_born_finite_L.py
python src/r15_finite_cell_allorders.py
OPENBLAS_NUM_THREADS=1 python src/r15_continuum_enclosure.py
(cd tex && pdflatex -interaction=nonstopmode -halt-on-error topological_casimir_torque_r15_cumulative.tex)
# repeat pdflatex twice for resolved labels
```

The figure and PDF are supplied. SHA-256 manifest paths are relative to this package directory.

## Research scope

R15 proves the complete finite-period signed difference at the original contrast for all L >= 900 um, and for independent contrasts <= 0.033 at all L >= 4000 um, with the same zero-mean electrostatic sector. R15 also independently certifies the isolated full torque between 3.149 and 8.679 reference units at the original geometry, temperature and contrast, and produces an independently solved finite-rank Maxwell-volume response trial with a global continuum-error budget. All unresolved self modes are bounded, not individually solved. The calculation does not constitute a precision exterior multipole T-matrix decomposition, an empirical dielectric fit or a fabricated-device measurement. The residual-refinement principle in the manuscript is a proof of convergence, not an executed arbitrary-precision computation.
