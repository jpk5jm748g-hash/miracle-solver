# V19 proof and design ledger — 14 December 2026 (KST)

Input: V18 cumulative ZIP, 67/67 SHA-256 records matched. V1–V18 sections, source code, original data and logs are retained. The single cumulative PDF/TeX supersedes the previous manuscript; historical README, status and manifest are retained under logs. No physical Hamiltonian has been changed.

| Obligation | Status | Scope |
|---|---|---|
| Inherited V1–V18 theorems | RETAINED | Original hypotheses; legacy numerical replay performed, not independent proof review of all inherited theorems |
| Local Gibbs perturbation trace-distance bound | PROVED | All positive temperatures, bounded perturbation even with unbounded onsite Hamiltonian |
| Optical kinetic weight bound | PROVED | Full untruncated Hubbard–Holstein model; every disorder realization, every finite box, all positive temperatures |
| Joint finite-temperature linear-resistivity / operational Planckian window bound | PROVED IMPLICATION | Ward-complete positive bulk optical measure, assumes actual finite positive dc and the stated rate and resistivity tolerances |
| Negative current-correlation area and central-window depletion | PROVED IMPLICATION | Finite even positive current measure; high-temperature consequences use inherited V8 scaling, assume a positive finite dc and a Planckian operational asymptote; neither is proved by this implication |
| Coupled projected-force spectral representation | PROVED | Even positive matrix measure with finite second moment; normalize on support of total mass |
| Reciprocal infrared power-law exponents | PROVED IMPLICATION | 0<p<2, positive definite leading coefficient; exponent of target model unknown |
| General-temperature optical mass uniqueness | PROVED | Full model, at differentiability points of quenched pressure in t1, not full spectral uniqueness |
| General-temperature local moment intervals | PROVED | Bounded auxiliary sources; polynomial cutoff error uses inherited V13 bounds. Probe differentiability at zero not established |
| Hydrodynamic residual error propagation | PROVED | Exact projected-memory identity; residual convergence not proved |
| Full interacting critical weak-hopping scaling | NOT CLOSED | V17 bounds only; V18 critical function quadratic only |
| Fixed nonzero hopping, 3D interacting positive finite dc | NOT CLOSED | Infrared spectral slope / projected-force spectrum not evaluated or controlled uniformly at zero resolution |
| Actual linear-T dc resistivity | NOT CLOSED | Requires actual dc and its temperature dependence; V19 provides only constraints |
| Microscopic Planckian lifetime | NOT CLOSED | Operational rate not a microscopic lifetime; V19 gives necessary negative-correlation / depletion tests |
| General-temperature interacting bulk spectral uniqueness | NOT CLOSED | Optical mass alone is insufficient; source derivatives or equivalent phase-resolved data needed |
| Conducting hydrodynamic and driven reservoir limit | NOT CLOSED | Quantitative residual transfer, not microscopic convergence or boundary constitutive theorem |
| Corbino fixture and metrology | DESIGN / ANALYTIC MODEL RETAINED | V18 dimensions, electrical/thermal/optical readout and reference calculations retained. Not fabricated or material-calibrated |

## Executed verification
- V18 input SHA-256: 67/67 matched.
- 19 inherited Python scripts executed in a separate temporary working directory with single-thread BLAS; all exited 0, all 19 generated JSON files byte-identical to retained records. All replay logs and comparison JSON included; original results unchanged.
- V19: 48 finite spinful Gibbs trace-distance/kinetic tests (including spin exchange and finite oscillator cutoffs), 192 noncommuting matrix-memory comparisons, 15 Abelian power scaling entries, 128 hydrodynamic residual tests and three analytic example central-notch cases. Maximum trace-distance to theoretical upper-bound ratio 0.8972970669609128; max matrix relative residual 4.052339618593667e-14; max force-mass residual 9.891913480844064e-15; max Abelian constant relative residual 2.3989245687439704e-15. All assertions passed. The matrix weights are genuinely noncommuting (max sample commutator norm 0.15783561661383583).
- A4 PDF compiled with pdflatex three passes, 101 pages. No overfull or undefined-reference warnings in final log. First page, new proof pages 86–91, final ledger and references rendered and visually inspected. Existing fixture not redesigned. Compile log included.
- Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0 for new script. Finite cutoff tests are regression checks, not evidence replacing untruncated algebra. Power-law integrals use floating-point quadrature, not certified interval bounds.

## Decisions and limitations
No new source of dissipation, bath, phenomenological lifetime, or change of physical parameters was added to the Hamiltonian. Auxiliary pressure sources are diagnostic and removed at zero. No material-specific measurement or fabrication, independent external review, formal proof checker or interval-arithmetic verification has been performed. No GitHub Actions or Deepnote used; the calculations were internal and did not require a specialist external solver. Some implications depend on inherited theorems; replay of numerical checks is not a proof audit of their analytic estimates. The original five dynamical obligations remain **NOT CLOSED**. A universal positive finite dc theorem across the entire parameter family is already ruled out by the ballistic and localized subfamilies. A phase-specific proof of the interacting conducting regime remains the actual goal.
