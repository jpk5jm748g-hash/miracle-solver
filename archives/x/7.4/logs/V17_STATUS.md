# V17 proof ledger — 3 December 2026 (KST)

Author: Han Jae Jun, Chungnam National University. Input: V16 cumulative ZIP; 38/38 recorded SHA-256 entries matched before modification. The separate available V16 TeX also matched the archived TeX. V17 retains the preceding mathematical sections, adds Section 27, updates the abstract/conclusion/ledger and preserves the V16 Corbino blueprint. It relies explicitly on the inherited V7 two-source cluster domain, V10/V13 oscillator moment bounds and fixed-resolution bulk limits, V15 atomic spectral calculation, and V12/V16 quadratic localization estimates. No independent complete re-proof of those inherited statements is claimed.

| Obligation | Status | Exact scope |
|---|---|---|
| V1–V16 exact identities and bounds | RETAINED | Original hypotheses; not independently audited in their entirety in V17 |
| V17 graph-weighted two-source covariance | PROVED in inherited cluster domain | Arbitrary fixed positive beta, sufficiently small hopping; bounded-support number graph norms; O(lambda^(2/3)) static difference |
| Gaussian-folded atomic resolvent | PROVED | W>0, all fixed U,g, omega0>0, full oscillator Hilbert space; local coefficient squared average O(eta^(-1)) |
| Full normalized charge–heat matrix convergence on all power paths 0<a<1 | PROVED | eta=lambda^a, fixed positive beta, fixed microscopic parameters, small-hopping bulk limit; not fixed-hopping dc |
| O(sqrt(lambda)) matrix error at eta=sqrt(lambda) | PROVED | Same domain; improves V16 logarithmic error |
| Critical resolution eta=c lambda | PROVED — bounds | Positive definite lower bound and finite upper bound, c>0 fixed; no uniqueness of limiting matrix shown |
| Quadratic critical matrix comparison | PROVED | Explicit factors (1+2 B_h/c)^(-2), (1+2 B_h/c)^2 relative to atomic matrix in each direction; no exact scaling function |
| Quadratic localized a>1 paths, actual zero dc and frozen density | RETAINED, PROVED in stated subfamily | U=g=0; V12/V16 sufficient localization domain. Power-path separation now covers a<1, a=1 bounds, a>1 |
| Actual positive finite 3D interacting dc at fixed nonzero hopping | NOT CLOSED | Uniform low-frequency interacting conducting-phase control missing |
| Actual fixed-hopping linear-T resistivity | NOT CLOSED | Joint optical limits and ordered atomic laws do not determine actual dc |
| Microscopic Planckian lifetime | NOT CLOSED | Finite resolved operational rates not microscopic scattering times; no conducting-phase rate theorem |
| General-temperature interacting bulk uniqueness | NOT CLOSED outside inherited regimes | All positive temperatures at sufficiently small hopping; no unrestricted 3D phase uniqueness |
| Actual conducting hydrodynamic and reservoir limit | NOT CLOSED | No conducting diffusive-scale projected-kernel theorem or driven reservoir boundary limit |
| Corbino measurement blueprint | INCLUDED | V16 Fig. 1 retained; conceptual geometry/circuit, not validated material, contact, or fabrication specification |

## Actual executed validation
- Internal Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, single-thread execution: all 18 regression scripts exited successfully and 18 JSON records generated.
- V17 displaced-frame three-site, two-electron 120-state system, two oscillator levels/site (finite test only): 1,952 nonzero transition entries, maximum integer phonon gap residual 8.881784197001252e-16; eight period-resolvent comparisons, maximum 1.9131948672901813e-14.
- 36 interacting resolvent identity tests; maximum relative residual 2.7150961224653806e-13. 36 variational lower-bound tests pass; maximum lower/actual ratio 0.9996401450157004. Maximum residual-norm/upper-bound ratio 0.8374035015916408.
- 256 quadratic relative-resolvent comparisons, maximum ratio to proven bound 0.7498123584429881; 64 thermal-weight vector comparisons, maximum ratio 0.13378524957309343. All pass.
- Six folded Gaussian quadratures (floating point, not outward-rounded interval arithmetic) confirm finite test behavior of eta times the folded denominator integral.
- Three pdflatex passes succeeded. A4 89 pages. Final compile log has no overfull-box or undefined-reference warnings. Rendered title, new pages 76–81, blueprint, ledger and final pages visually checked in MuPDF.

## Scope and decisions
Overall NOT CLOSED. This revision deliberately replaces the weaker short-time Taylor bound with a local resolvent argument in the same microscopic model. It establishes the missing intermediate weak-hopping power window and critical-scale brackets; it does not extrapolate them to fixed-hopping dc. Constants are not evaluated as material-specific numerical predictions. The Gaussian-folding proof uses the exact quantum oscillator comb, and finite numerical cutoffs appear only in verification. No changes were made to the target Hamiltonian or physical definition of conductivity. The existing V16 Corbino blueprint remains unchanged; no fabricated device is claimed. All regression evidence is finite and floating point. No specialized external solver, GitHub Actions, Deepnote, experiment, independent formal proof checker or external peer review was used. The remaining core problem is true long-time low-frequency control of the 3D interacting conducting regime, together with its temperature dependence and hydrodynamic/reservoir limit.
