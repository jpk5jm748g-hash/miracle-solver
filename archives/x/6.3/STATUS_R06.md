# BQED–GTSM R06 — 2026-12-12 KST

## New CLOSED model-level results
- Input R05 manifest verified (97 entries plus manifest). Same rounded mass M=7294.29954171 and same nonrelativistic point-Coulomb Hamiltonian throughout.
- Exact rank-five (even) / rank-four (odd) repulsion comparison and LDL inertia: second S-sector min-max lower thresholds -2.166 and -2.071 Ha, including finite nuclear mass. Complement -37/18 Ha. Exact rational matrices and pivots in sector_r06_results.json.
- Degree-30 exchange-odd 2600-term continuum energy certificate, variance upper approximately 5.84849888057241e-11 Ha^2; frozen coefficients rechecked by exact same engine (verify_r06_energy.log PASS). With new gap, outward energy [-2.174930191273,-2.174930190709] Ha. Width 5.64e-10 Ha = 3.710941731162 MHz. Finite-mass singlet (prior 946-term frozen trial with new gap) [-2.903305006422,-2.903304550778] Ha.
- Odd angular Hardy and Rellich inequalities give weighted squared difference <= 8YX'/15. New exact trial and state bounds: pair contact zero, Araki–Sucher [0.038592118067,0.039098414034], error radius <= 0.000253560418 (205.54-fold reduction from R05). The selected static m alpha^5 pair term propagated radius is below 0.240758 MHz, not the total QED uncertainty.
- 56-vector direct dual current and force lower functionals, rational matrix intervals, 139-node convex integral bounds. Frozen replay PASS with archived matrix intervals (not an independent matrix construction). Initial finite-mass triplet Bethe logarithm [3.160828844115,6.485330563928]. With tighter scalar and source bounds, frozen coefficient refinement [3.186690842595,6.465049756184]. Width 34.40% smaller than R05. No literature helium Bethe log input. Singlet Bethe logarithm unchanged in R06.
- Exact rounded-model NR ionization frequency bracket and error ledger in budget_r06_results.json. No empirical fitting.

## OPEN / PARTIAL
- Displayed NR triplet width remains 7.7765 times the historical 0.4772 MHz difference; variance target to match that scale approximately 7.53767e-12 Ha^2. Matching that scale alone would leave no budget for other contributions.
- Precision interacting Bethe logarithm still substantially wider than published numerical precision. Singular nuclear/contact and relativistic matrix elements remain too broad. No completed calculation of full m alpha^6, m alpha^7, m alpha^8 and higher matched hard/soft pieces, radiative recoil and nuclear structure/polarization. Finite-cutoff formal results do not give regulator-uniform full QED.
- 2026 literature check confirms the published Rydberg discrepancy and a proposed positronium test; no resolution inferred. Universal relativistic few-body theory and helium discrepancy NOT CLOSED. No claim of priority or peer review.

## Execution and reproducibility
Local Python integer/rational arithmetic with NumPy/SciPy floating proposals; no new external professional solver was necessary, no GitHub/Deepnote or repository mutation. Historical R01 external evidence preserved. Matrix construction executed once; frozen response replay uses exact archived intervals, optional matrix regeneration available. Scalar rerun uses same exact engine, not an independent numerical algorithm. No physical apparatus needed for atomic spectroscopy model; computational blueprint retained.

- PDF: 52 A4 pages compiled in three passes; all 52 rendered and contact sheets inspected; no overfull boxes or undefined references. Inherited PDF-bookmark math token warnings only.
