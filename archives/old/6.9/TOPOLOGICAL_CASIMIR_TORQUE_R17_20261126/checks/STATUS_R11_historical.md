# Topological Casimir Torque R11 — Exact local proof audit

Date: 2026-11-19 (KST)  
Author: Han Jae Jun, Chungnam National University.  
Canonical cumulative source: `tex/topological_casimir_torque_r11_cumulative.tex`.

## R11 definitions and rigorous statements — CLOSED

1. **Zero-mean periodic electrostatic convention.** The Green function solves
   `-Δ Φ_L = Σ_{m∈Z³} δ(x+Lm) - L^-3`, with cell mean zero. The homogeneous
   static electric-flux sector is excluded, exactly as in R10.
2. **Global trace identity on the regular part.** For `|r|<L`, the smooth
   difference `B_L=4π Hess(Φ_L-1/(4π|r|))` obeys
   `tr B_L(r)=4π/L³`. It extends across `r=0`.
3. **Cubic-origin isotropy.** Cubic lattice symmetry gives
   `B_L(0)=(4π/(3L³)) I`. Evenness and scaling yield
   `B_L(r)=(4π/(3L³))I+O(|r|²/L⁵)` at fixed pair separations.
4. **Finite 3D static Born leading correction.** The exact zero-frequency Born
   difference is `kBT χ_A χ_B/(12π L³) * I_AB + O(L^-5)`, where `I_AB` is
   explicitly defined as a finite, absolutely convergent 3D×3D volume integral.
   The sign of this *general finite-volume coefficient* is not claimed.
5. **Ideal Möbius centreline sign theorem.** With the m=+ texture,
   `J(t)=<sin²s (t²-2+t cos s)/(2(1+t²-2t cos s)^(5/2))> < 0`
   for every `0<=t=R/d<1`. The coefficient in units of the static point
   reference is `(16π/3)(d/L)³ J(t)`. Reflection m=- reverses its sign.
6. **All-orders leading-coefficient *representation*.** A finite-rank
   resolvent identity expresses the coefficient of L^-3 in the full relative
   Maxwell free energy and torque through a 3×3 trace Q(theta), with fixed
   smooth compact bodies and the same static zero-mode prescription.
   This closes the formula, **not the sign or numerical value of Q'(theta)**.

## Independent numerical checks — REPRODUCED, not interval certified

- Ewald static Hessian computed with direct real- and reciprocal-lattice sums.
  Its trace agrees with `4π/L³` to floating-point tolerance, at L=80,100,160,320 μm.
- At R/d=1/4 the exact integral is `J=-0.5248997101183317...`, and the
  scaled asymptotic correction is `-8.794779056955536...`.
- Direct Ewald ring integration gives -8.774246951, -8.781674311,
  -8.789680930, -8.793508860 for L=80,100,160,320 μm, tending to the
  analytic coefficient. These are floating-point tests, not exact interval bounds.
- An independent 6×6 finite matrix demonstrates convergence of the relative
  determinant's finite-difference slope to the analytic finite-rank trace
  coefficient. It is not a 3D Maxwell simulation.
- The original R10 exact-fraction code was rerun. Its output passed and
  reproduced the L=80/100 rational positivity margins. This confirms arithmetic
  regression but does not independently certify every upstream R1–R9 lemma.

## Exact boundary / simulation handoffs

- The sign of the R11 centreline static Born correction is **not** the sign
  of the complete finite-contrast periodic Maxwell correction. An evaluation
  or independent bound on Q'(theta) is needed for that sign.
- The general finite-volume static Born coefficient I_AB is an explicit integral;
  R11 has not certified its sign for the full finite-thickness bodies.
- The cubic image coefficient depends on the mean-zero scalar-potential
  convention. Different electromagnetic harmonic-flux ensembles may change it.
- No independent 3D continuum full-T-matrix interval solve, measured dielectric
  dispersion, manufacturing tolerance audit or experimentally detected torque.
- Previous R1–R10 statements remain in the cumulative manuscript with their
  original assumptions; R11 does not silently promote inherited results.

## Packaging

- 54-page A4 PDF, captioned figure 13, LaTeX source, numerical scripts and data.
- PDF page dimensions and visible text bounding boxes inspected with PyMuPDF;
  no page-boundary overflows. LaTeX compiled without unresolved citations,
  undefined labels or overfull hboxes.
- Individual artifact digests and archive CRC checks are included separately.
