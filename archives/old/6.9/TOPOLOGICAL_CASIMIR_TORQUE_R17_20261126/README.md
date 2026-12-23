# Topological Casimir Torque — R17 cumulative research package
Han Jae Jun, Chungnam National University. 2026-11-26 KST.

Authority: `topological_casimir_torque_r17_cumulative.pdf` and `tex/topological_casimir_torque_r17_cumulative.tex`. Historical R1–R16 content is preserved, with R17's new section and updated abstract/conclusion. This is a completed report of the stated mathematical and numerical results, not a claim that all high-precision numerical targets are met.

## Reproduce R17
Python 3, NumPy, SymPy, ordinary IEEE-754 binary64 arithmetic without fast-math, and LaTeX with the listed packages.

```sh
python src/r16_exterior_certificate.py
python src/r17_all_mode_certificate.py
OPENBLAS_NUM_THREADS=1 python src/r17_higher_blocks.py
(cd tex && pdflatex -interaction=nonstopmode -halt-on-error topological_casimir_torque_r17_cumulative.tex && pdflatex -interaction=nonstopmode -halt-on-error topological_casimir_torque_r17_cumulative.tex)
```

New outputs:
- `results/r17_static_sphere_J84.json`: exact rational static sphere entries in axis-aligned normalized harmonic basis (m>=0, multiplicities supplied).
- `results/r17_truncation_budget.json`: exact rational angular, self-response series, Matsubara and interbody tail bounds, plus remaining evaluation budget. Display decimals are not used for proof comparisons.
- `results/r17_higher_blocks_J3_N17.json`: directed entry enclosures in an explicitly recorded real solid harmonic regular-field basis. Self response enclosed by positive contraction, not resolved at high precision.

See `checks/STATUS.md` for exact scope and open numerical interfaces. Earlier replay instructions are retained in `checks/README_R16_historical.md` and inherited logs. R15 full continuum calculation is not rerun in R17. The archived results are theoretical calculations, not measurements. The SHA256SUMS.txt file lists all other members with relative paths.
