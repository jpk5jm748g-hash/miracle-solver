# R14 — Topological Casimir Torque: exact local proof-verification ledger

Date: **2026-11-24 KST**. Author: **Han Jae Jun, Chungnam National University**. Authority: `tex/topological_casimir_torque_r14_cumulative.tex` and the 69-page matching A4 PDF.

## R14 result A: all-orders signed infinite-period coefficient (CLOSED under the declared model)

**Precise claim:** for the original 3D finite-thickness Möbius optical ribbon and the **homogeneous uniaxial spherical** probe at 2 µm center distance, with static positive amplitudes independently varying over `0 < chi_A, chi_B <= 33/1000`,

`Q'_+(0) < -chi_A*chi_B*V_A*V_B/(7000 um^3) < 0`, and `Q'_-(0)=-Q'_+(0)`.

A stronger bound `Q'_+(0)<-chi_A*chi_B*V_A*V_B/(400 um^3)` holds uniformly for amplitudes up to `1/50=0.020`, the original materials. This resolves **the exact contrast-0.020 failure of the R13 generic Schur majorant** for the sign of the all-orders **L^-3 coefficient**; it does not assert the finite-L sign of the full thermal determinant.

**Proof local chain:**

1. R13 signed finite-body static Born integral is used as an analytic prior lemma: `I_AB/(V_A*V_B)<-G`, with `G=539041543268/12490208085033 um^-3`. R13's exact geometry, R12 finite-body Taylor bound, and weighted Jensen identity are retained.
2. For the longitudinal projection `P`, `D=chi_A*Pi_A+chi_B*Pi_B`, and constant-column embedding `J`, the full relative trace equals the difference of `J^* D(I+PD)^-1 J`. Its derivative is `E^* D' E`, by the exact `d[D(I+PD)^-1]=(I+DP)^-1(dD)(I+PD)^-1` identity.
3. The uniform-ball Newton potential yields `P_BB(J_B v) = J_B v/3` **exactly**; the projector identity `(I-t Pi_B) Pi_B' (I-t Pi_B)=(1-t)Pi_B'` cancels the redundant spherical dressing in the cross derivative. The exact quadratic scattering term is retained.
4. Self-consistent optical-axis projected field norms obey a positive 2x2 linear comparison system. A Hilbert–Schmidt transfer bound plus its nonnegative inverse gives a uniform contrast envelope. No direct 3D Maxwell PDE discretization is substituted for the algebra.
5. The code `src/r14_spherical_resolvent_certificate.py` proves all rational comparisons, including pi bounds via Machin's identity and alternating series, using exact `fractions.Fraction`. Margins: at 0.020, `>1/400 um^-3`; at 0.033, `>1/7000 um^-3`. The inferred full-thermal large-L coefficient uses the exact R11 zero-mode relation with exponentially suppressed positive Matsubara periodic images.

## R14 result B: finite-L static Born sign (CLOSED for that order only)

**Precise claim:** for each cubic period `L>=260 um` and every positive second-Born amplitude factor, the signed difference `tau_{+,L,0}^{(2)}(0)-tau_{+,infty,0}^{(2)}(0)` is strictly **negative**; the mirror-related difference is positive.

**Proof local chain:**

1. The exact mean-zero cubic electrostatic image Hessian has `B_L(0)=4*pi*I/(3L^3)`.
2. The fourth derivative of `1/r` has a global multilinear operator majorant `204/r^5`; pairing opposite nonzero lattice images and Taylor's theorem yields an explicit `102 D^2 sum_{n!=0}(L|n|-D)^-5` bound.
3. An exact rational finite-cube enumeration and infinity-shell integral prove `sum_{n!=0} |n|^-5 < 11`. Therefore `||B_L(r)-4*pi*I/(3L^3)|| <= 1122 D^2/[L^5(1-D/L)^5]` for `|r|<=D<L`.
4. For the original geometry `g=1.41 um`, `D=2.59 um`. The static Born sign comparison is `c_L*G > 4*e_L/g^3+(c_L+e_L)^2`. At `L=260 um`, the exact rational gap exceeds `7e-10 um^-6`. Both `e_L/c_L` and `(c_L+e_L)^2/c_L` decrease with increasing `L`.
5. The program `src/r14_periodic_born_finite_L.py` certifies the entire comparison with `Fraction`; at 250 um the stated **majorant** does not certify the sign, so no smaller threshold is claimed.

## Independent checks and provenance

- `src/r14_spherical_schur_matrix_check.py`: synthetic positive 6x6 block check of the exact derivative and sphere reduction: PASS (maximum roundoff discrepancy `2.2e-17` for the reduction). **Not** a 3D continuum Maxwell simulation.
- Exact symbolic verification of R13 weighted Jensen `f''`: PASS (`SymPy simplify = 0`).
- `src/r13_allorders_periodic_sign.py`, `src/r12_finite_thickness_sign.py`, `src/r11_cubic_green_and_torque.py`, `src/r10_periodic_certificate.py`: R13–R10 replay PASS. R12 numerical cubature remains a floating-point consistency check.
- R14 LaTeX: 69 A4 portrait pages; all 69 rendered and inspected, no overfull TeX boxes, missing references or text geometry overflow. The 2 new figures have captions.
- `results/r14_exact_spherical_resolvent.json`, `results/r14_finite_L_static_born.json`, and `results/r14_spherical_matrix_check.json`: reproducible evidence. `checks/SHA256SUMS.txt` and outer ZIP SHA-256 supplied.

## Exactly bounded remaining interfaces (NOT CLOSED in R14)

1. **Full finite-contrast Maxwell determinant's signed *difference* at a specified finite `L`:** R14 result A is an all-orders `L^-3` coefficient; result B is finite-L but strictly second Born. A complete finite-L nonperturbative sign needs a signed enclosure of the full finite-cell remainder beyond coefficient order. (R10's separate finite-cell **total torque** positivity is a different proposition.)
2. **Certified independent 3D continuum full-contrast scattering solution** with mesh/interval convergence, T-matrix spectrum, and error propagation to torque: only synthetic algebra and exact operator inequalities are present.
3. **Measured causal dielectric spectrum, microfabrication geometry, calibration, and torque signal-to-noise:** the Lorentz dielectric is a physically admissible specified mathematical model, not experimental data. No 100% experimental efficiency or unmeasured material response is claimed.

This ledger defines all `CLOSED` labels locally. Conditional use of earlier proven lemmas and the explicit static zero-mode convention is preserved; a solved higher-order coefficient is never confused with a measured force or a fixed-period all-orders sign.
