# Topological Casimir Torque — R11 cumulative manuscript and verification package

**Date:** 19 November 2026 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Title:** Reflection-Odd Casimir Torque from a Möbius Dielectric Ribbon — R1–R11 cumulative analytic verification

## Deliverables

- `topological_casimir_torque_r11_cumulative.pdf`: 54-page, A4 portrait English cumulative manuscript.
- `tex/topological_casimir_torque_r11_cumulative.tex`: complete R1–R11 LaTeX source.
- `src/`: retained historic reproducibility scripts and new R11 Ewald/response checks.
- `results/`: recorded rational and numerical results, separated by verification status.
- `figures/`: 13 captioned research figures, including the new R11 large-period check.
- `checks/STATUS.md`: proof ledger, inherited premises and exact scope.
- `checks/SHA256SUMS.txt`: individual retained-file digests.

## New R11 results

The zero-mean cubic periodic Poisson Green tensor satisfies an **exact** trace identity
`tr(K_{0,L}(r)-K_0(r))=4*pi/L^3`, as well as an **exact** regular-origin identity
`K_{0,L}(0)-K_0(0)=4*pi/(3*L^3)*I` (regularized difference only).
The smooth local difference starts with this isotropic term and has an O(L^-5)
position-dependent remainder at fixed geometry. For the finite dielectric bodies,
the **static second-Born** torque admits an exact leading L^-3 coefficient given
by an explicit 6D integral. For the ideal Möbius centreline / point-probe reduction,
its sign is strictly negative for m=+ and positive for m=-, for every 0<=R/d<1.
A distinct all-orders Maxwell formula gives the leading finite-cell response as a
finite-dimensional trace of the *isolated-space* resolvent; its sign is not claimed
without evaluating that trace. The static harmonic zero-flux convention of R10 remains essential.

### Reproduce

From this directory:

```bash
python src/r10_periodic_certificate.py results/r11_r10_replay.json
python src/r11_cubic_green_and_torque.py
python src/r11_finite_rank_perturbation_check.py
python src/r11_plot.py
cd tex
latexmk -pdf -interaction=nonstopmode -halt-on-error topological_casimir_torque_r11_cumulative.tex
```

Required Python packages are in `requirements.txt`. An installed LaTeX distribution with
`pdflatex`, `latexmk`, `bbm`, and the listed AMS/graphics packages is necessary.

## Interpretation

The R11 exact identities and centreline sign follow analytically from the chosen
Poisson equation, cubic symmetry and Maxwell Born interaction. Numerical Ewald
quadrature confirms the coefficient's large-L limit but is not an interval-rounded
continuum T-matrix verification. The inherited R7–R10 full-determinant certificates
are retained and their R10 rational script is replayed, not independently replaced
by the R11 centreline calculation. No measured device torque is claimed.
