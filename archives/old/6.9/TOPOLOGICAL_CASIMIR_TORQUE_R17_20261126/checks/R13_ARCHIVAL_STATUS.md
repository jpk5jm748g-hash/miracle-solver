# R13 — exact local proof verification ledger

**Date:** 2026-11-21 (KST).  **Author:** Han Jae Jun, Chungnam National University.  **Authority:** `tex/topological_casimir_torque_r13_cumulative.tex` and matching PDF (63 A4 portrait pages).

## R13 newly established statements — CLOSED under the specified Maxwell model

1. **Exact Jensen strengthening, no numerical quadrature needed.**  The R11 centerline factor at `R/d=1/4` satisfies `J(1/4)<-1984/4913`.  Proof: represent the integral as `-(1/4) E[f(cos s)]` under density `sin^2(s)/pi`; the exact identity `f''(c)=5(183-12c)/[256(17/16-c/2)^(9/2)]>0` and `E[cos s]=0` yield the strict inequality.  Verified by independent SymPy differentiation.
2. **Physical finite-thickness static Born coefficient, not a vanishing-thickness replacement.**  Reusing the R12 exact spherical mean-value reduction and verified second-order cross-section enclosure yields `I_AB/(V_A V_B)<-539041543268/12490208085033 um^-3`, which is `-0.0431571307377923... um^-3`.  Original three-dimensional dimensions `R=0.5, a=0.03, b=0.015, r_B=0.06, d=2` micrometres are unchanged.
3. **Exact all-orders static Maxwell Schur derivative identity.**  Set `P_0` to the bounded, positive, longitudinal Maxwell orthogonal projection; use positive dielectric multiplication operators and the full two-body inverse `(I+W)^-1`.  The relative rank-three resolvent trace `Q(theta)` has the exact Schur decomposition and explicit `|Q'(theta)-Q_1'(theta)|` bound in the manuscript.  This includes every intra-body dressing and every inter-body round trip, without a Born approximation.
4. **Uniform finite-contrast rectangle.**  Exact rational evaluation of the Schur bound at `0<chi_A,chi_B<=1/200` shows normalized leading derivative magnitude `>0.0068659071628 um^-3` and normalized complete resummation remainder `<0.0052101968863 um^-3`.  The remaining signed margin `>0.0016557102765 um^-3 >1/650 um^-3` proves `Q'_+(0)<-chi_A chi_B V_A V_B/(650 um^3)<0` for the **entire** rectangle.  By mirror covariance `Q'_-(0)=-Q'_+(0)`.
5. **Signed full-thermal Maxwell periodic-image asymptotic.**  The exact R11 zero-frequency image formula gives `tau_L-tau_infty=(k_B T/(6L^3)) Q'(0)+O(L^-5)` at fixed positive temperature; positive Matsubara images are exponentially small.  Hence the **leading large-L coefficient** is strictly negative for the positive-handed structure and strictly positive for the mirror.  No unsupported numerical finite-L threshold is claimed.

## Reproduction and independently checked interfaces

- `python src/r13_allorders_periodic_sign.py` — all decisive inequalities in exact `fractions.Fraction` arithmetic: **PASS**.  JSON: `results/r13_exact_allorders_sign.json`; log: `checks/r13_exact_rational.log`.
- `python src/r12_finite_thickness_sign.py` — all four 3D quadrature grids and historic rational sign inequality: **PASS**.  Normalized numerical integral `-0.0656210176691308 um^-3`, inside the R13 stronger exact enclosure.  The quadrature is a floating-point consistency check, not an interval 3D-field proof.
- Independent symbolic differentiation of the Jensen `f''(c)` identity: **PASS**.
- `python src/r13_schur_matrix_check.py` — synthetic finite-dimensional positive-projector Schur and derivative consistency test: **PASS**.  It is **not** a full-continuum 3D Maxwell field solve.
- `python src/r13_certificate_plot.py` — explanatory illustration; all logical decisions come from fractions, not pixels or floating-point plotting.
- `latexmk -pdf -halt-on-error ...` — **PASS**, 63 pages, A4 portrait, no text-span overflow, no undefined citations/labels, no overfull TeX boxes after final build.  Sampled pages 56–60 are rendered in `checks/r13_contact_sheet.png`.

## Precise scope boundary

- **NOT CLOSED by R13:** the sign of the *all-orders periodic-image coefficient* for contrasts 0.020, a certified sign of `tau_L-tau_infty` at a specified finite `L`, a continuum full 3D T-matrix simulation with interval arithmetic, an experimentally measured dispersion law or torque.
- The R13 sign of a **difference** is compatible with R10's separate positivity of the total periodic torque `tau_L`.
- Former R1–R12 theorems are retained verbatim as cumulative lineage; R13's decisive new chain uses specifically the R11 periodic resolvent identity and R12 finite-body geometry estimate. Re-running earlier scripts tests reproducibility, not independent experimental validation.

## Publication and mathematical integrity

The new proof uses only standard electromagnetic response theory, positivity of the static longitudinal Maxwell projector, finite-rank determinant perturbation, elementary operator inequalities, Schur complements, Jensen's inequality, and exact rational arithmetic.  It does not propose regulator-generated forces, energy generation over closed cycles, or topological quantization of the torque.

## R10/R11 regression replay on R13 source

- `python src/r10_periodic_certificate.py`: PASS, exact rational certificate and declared 80/100/150-micrometre comparisons reproduced (`checks/r13_r10_regression.log`).
- `python src/r11_cubic_green_and_torque.py`: PASS, Ewald trace and cubic-image centreline convergence at 80/100/160/320 micrometres reproduced (`checks/r13_r11_regression.log`).
