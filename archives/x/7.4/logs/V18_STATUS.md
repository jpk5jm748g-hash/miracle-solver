# V18 proof and design ledger — 12 December 2026 (KST)

Input: V17 cumulative ZIP. All 40 input SHA-256 entries matched. All V1–V17 mathematical sections and numerical data are retained; V18 adds Section 28, dimensioned fixture and optical metrology, updated abstract/ledger/conclusion and references. No change to the Hamiltonian. Old PDF/TeX are superseded by the single cumulative manuscript. The original V17 ledger/README/hash manifest are retained under logs for historical traceability, not as a second manuscript.

| Obligation | Status | Scope |
|---|---|---|
| Inherited V1–V17 theorems | RETAINED | Original hypotheses and inherited estimates; not independently re-proved in full |
| Quadratic critical scaling function | PROVED (analytic) | U=g=0, W>0, fixed beta, mu, c>0; eta=c lambda; bulk first; full charge–heat matrix; O(lambda^(1/8)) bound with volume-independent constants |
| Full interacting critical scaling function | NOT CLOSED | V17 bounds only; V18 two-site one-particle reduction does not apply to many-body resonances |
| Ordered critical thermoelectric ratios and operational rate | PROVED | Quadratic subfamily only, not dc; T limits taken after critical weak-hopping limit |
| Optical finite-band mass bounds | PROVED | Positive spectral measure with zero bulk Ward correction; actual instrument bin uncertainties must be supplied |
| Fixed nonzero hopping, 3D interacting positive finite dc | NOT CLOSED | Low-frequency dynamical control in conducting phase missing |
| Actual linear-T dc resistivity | NOT CLOSED | Ordered optical high-T law insufficient |
| Microscopic Planckian lifetime | NOT CLOSED | Resolved rate is not a microscopic lifetime |
| General-temperature interacting bulk uniqueness | NOT CLOSED | Retains restricted regimes; no unrestricted 3D Gibbs uniqueness |
| Conducting hydrodynamic/reservoir limit | NOT CLOSED | No microscopic closure of local thermal/electrical boundary constitutive law |
| Corbino fixture and electrical/thermal/optical readout | DESIGN / ANALYTIC MODEL | Fig. 2 and Section 29.3: radii, thickness, reference current, heat equation, electrical loading, optical inversion and error budgets. Reference coefficients and ideal boundary conditions, not material-specific/fabrication-validated data |

## Executed verification
- Input SHA-256 40/40 matched.
- All 18 inherited Python scripts re-executed in separate temporary directory; all exited zero, all 18 resulting JSON files byte-identical to retained records. Legacy stdout logs and comparison report included.
- V18 script executed successfully: 16 Gaussian pair quadratures, at lambda=0.002 maximum relative error 0.007742351705904339 across four c values. Gauss-Hermite and adaptive quadrature are floating point, not certified interval bounds.
- Finite 8-site open-cube Sobol ensemble, 32768 samples per lambda (four values). For lambda=0.01 and c=1 the relative error of the per-direction-one-bond normalized three independent matrix entries is 0.005343460083981173. This is a finite-volume, finite-ensemble numerical check with no rigorous statistical error bar.
- 256 normal-form tests: maximum unitarity residual 3.101260541460573e-16, maximum sample remainder ratio 1.5691420195556773 to lambda^2/delta (no claim of a certified optimal constant). Finite difference heating residual 2.596664203102783e-16; optical inversion residual 1.1677214766175423e-18 S.
- pdflatex final output: A4 96 pages. No overfull or undefined-reference warnings in last compile. New proof and figure pages, title, and ledger visually inspected using MuPDF; final adjusted heading and fixture verified. Raw final log included.

## Decisions, limitations, external verification
The newly resolved critical function uses a quadratic one-particle block reduction; this is an explicitly identified subproblem, not a substitution of U=g=0 for the original strong-interaction goal. The proof of bulk open/flat-twisted equality uses inherited V12 results. The constants in the analytic remainder are not evaluated numerically as certified material bounds. The reference fixture uses an isotropic homogeneous sample, perfectly thermostated inner/outer radial boundaries and an ideal high-impedance port; film properties and instrumentation targets were chosen for illustration and must not be represented as measured parameters. Optical inversion assumes the sheet and single-interface pulse model. Independent peer review, formal proof checking, outward-rounded interval verification, experiment, actual fabrication, and specialist external simulation have not been performed. No GitHub Actions or Deepnote used. The calculations use local Python and LaTeX only. Overall original goal: NOT CLOSED.
