# STATUS — Weyl Four-Geometry R13 (cumulative)

**Date:** 2026-11-20 KST  
**Author:** Han Jae Jun, Chungnam National University  
**Manuscript:** 71 A4 portrait pages, R1–R13 cumulative.

## Proof verifier ledger

| ID | Exact theorem / interface | Verification / scope | Verdict |
|---|---|---|---|
| R13-O1 | Unique minimizer of optimal Gaussian fractional exponent | Strict log-convexity of Gaussian moment and hopping sum; signs at both endpoint limits | CLOSED |
| R13-O2 | Optimized contraction threshold $\sigma_*/t=106.557145277317$, $s_*=0.798336525796$ | Exact implicit formula; independent SciPy root and 60-digit mpmath cross-check | CLOSED (formula); numerical digits approximate |
| R13-W1 | All-volume anisotropic weighted Green-block fractional-moment estimate | Exact block Schur, conditional Gaussian bound, induction on depleted graph | CLOSED |
| R13-W2 | Longitudinal rate with separate transverse weights | Algebraic solution of weighted contraction inequality | CLOSED |
| R13-P1 | Fixed-energy long-range resonant Green-function event bound | Markov inequality + exact three geometric series | CLOSED |
| R13-L1 | EFC and zero ordered Abel dc for $\sigma>\sigma_*$ | R13-W1 + cited **standard matrix-valued FMM-to-EFC localization theorem**, then previously proved R10 infrared result | CLOSED using explicitly identified published theorem |
| R13-D1 | Uniform-in-time exponential wavepacket axial tail | Spectral projector EFC + exact geometric-series tail | CLOSED under R13-L1 |
| R13-N1 | Exact finite-box Schur / random-site-independence diagnostics | 4 of 4 pass; not substituted for infinite-volume proof | PASS |
| R13-F1 | 71-page A4 PDF geometry, no overflow/blank page | Every page checked with geometric text coordinates; final pages rendered | PASS |
| R13-H1 | R12 prior files preserved exactly (excluding paper.tex, paper.pdf, README, STATUS) | 87 / 87 prior SHA-256 matches | PASS |

## Numerical reproducibility (natural units $t=1$)

- Optimal exponent: `0.7983365257964364`.
- Optimized threshold: `106.55714527731729` hopping units.
- Prior R12 $s=0.8$ threshold: `106.56178327509369`.
- $\sigma=128t$: $\kappa_x=\kappa_y=0.07318704088$, $\kappa_z=0.36588312787$ (strict weighted contraction).
- $\sigma=256t$, fixed energy and $|v_z-u_z|\ge25$, $A=1$: long-range resolvent event bound `1.16606692995e-06`.
- Exact 2-orbital hopping norms: $t,t,t/2$ confirmed.
- Finite-box Schur + onsite variable separation: 4/4 pass.

## Precision and physical interface

- $\sigma_*$ is an **optimal sufficient threshold for the stated Schur fractional-moment bound**, not a measured mobility edge or transition point.
- The anisotropic Green-function bound and its probability estimate are at fixed energy, **not a general time-domain conductivity inequality**.
- The model has full 3D iid scalar Gaussian disorder, and the high-disorder EFC-to-dc assertion uses an explicitly cited standard matrix-valued localization implication; the optimized real-energy FMM induction itself is proved in the manuscript.
- The derived zero Abel dc result is for the localization sector, with the thermodynamic limit taken before the zero-broadening limit. No arbitrary-disorder dc or negative magnetoresistance theorem is asserted.
- No prior R12 scientific files were deleted; only superseded paper.pdf, paper.tex, README, STATUS are replaced by R13 cumulative versions.
