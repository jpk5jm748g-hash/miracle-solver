# V12 — cumulative scoped-proof ledger

Date: 2026-12-01 (KST)  
Author: Han Jae Jun, Chungnam National University  
Scope: theory and exact local checks; no measurements. One cumulative English article.

## Provenance
The V11 archive remains unchanged outside this release. All 87 entries of its manifest matched on extraction. Historical sources, figures, ledgers and numerical files are preserved. The inherited 64 scoped entries are not all newly audited or independently proved in this edition. V11's ledger is preserved as `V11_STATUS_HISTORY.md`. Only the current main source/PDF, README, manifest and status are replaced, and the V12 section, verification script and result are added. No external GitHub solver was required or invoked; Python/SymPy are local elementary arithmetic checks.

## New scoped results (65–69; Section 26)

| ID | Result | Local status and limitations |
|---|---|---|
| 65 | Exact rational/rounded-integer all-mode transient bound, sharper initial no-slip radius | CLOSED in unchanged V3/V7 chart. C=10, alpha=7/50, K=25; radius 7/125000. Exact basin OPEN. |
| 66 | Finite positive mean winding intensity and balance of signed rates | Analytical proof under V8 strict finite-ring persistence and V11 connected qualifying-edge, independent nondegenerate OU hypotheses, for its positive-mass invariant law. Establishes finiteness using moment-form Norris lemma, Malliavin integration by parts and cut surface integrability. Numerical flux, uniqueness and continuum winding remain OPEN. |
| 67 | Pathwise continuum extinction at and below homogeneous critical pump | Analytical proof in scalar carrier-gauged, momentum-filtered model, any smooth real spatial detuning continuous in time, including finite smooth OU family with global solution. No converse at above-noise-shift threshold. |
| 68 | Gaussian acoustic bath forward/reverse spectral rates and trace-norm omission bound | Exact specified form-factor spectral integration, finite-system Davies reduction under the standard weak-coupling framework; thermal obstruction to exactly one-way jump. Material-specific coupling and cutoff-uniform limit OPEN. |
| 69 | Removal of fixed stopping radius in probability, diagonal polar-cutoff limit | Analytical proof at fixed finite slow time, with fixed-dimensional V11 polar equations and smooth-spatial finite-rank phase noise for continuum diagonal limit. No full original complex-field limit, no quantitative cutoff-uniform rate or thermodynamic universality. |

## Reproduction and exact checks
- `verify_v12.py` ran successfully with Python 3.13.5 and SymPy 1.14.0. Rechecks 14 old rational matrices at the V11 shift, the tighter bounds for modes 2–14, rational Machin enclosure for pi, and 801 exact fixed-point grid powers of the first shifted block (time step 0.01, 32 Taylor terms beyond identity, integer scale 10^80). The certified grid paired Frobenius bound is 9.1, and the observed grid maximum is approximately 9.0342845949 at t=3.06. The exact recurrence bounds the infinity-norm rounding/Taylor error by less than 10^-35 (final floating display ~1.94e-48). Analytic perturbation, interpolation and infinite-time estimates give C=10. No floating matrix exponential is relied on as proof.
- Joint nonlinear remainder inequality checked exactly. Radius 7/125000 = 5.6e-5, improvement factor 1.3965777778 over V11. Symbolic forward/reverse count commutators and acoustic spectral prefactor checked exactly.
- `results/v12_verification.json` records the output and software versions. No new stochastic simulation, numerical stationary density, measured input or independent formal proof-checker run. No historical simulation scripts were rerun wholesale.
- 94 A4 pages, 30 inherited figures. Main TeX compiled twice. New pages rendered and visually inspected. No overfull or undefined-reference messages in the final compile log; inherited amsmath warning and an underfull line remain.

## Remaining theoretical interfaces (excluding measurements)
1. General continuum nonvacuum invariant law above the actual noisy threshold and uniqueness; numerical value of finite-ring stationary flux for fully specified parameters, continuum crossing law and quasistationary exponent. Finite mean stationary rate on the persistent finite ring is now established analytically; this is not its numerical value.
2. Exact sharp no-slip attraction radius: 7/125000 <= r_ns <= 1. Not an equality.
3. Material-specific semiconductor exciton–photon–phonon overlap and transverse-band reduction, cutoff-uniform weak-coupling limit, and macroscopic condensation. The specified equilibrium acoustic bath is not the actual pumped material reservoir. Forward-only conversion is not exact at nonzero bath temperature in that equilibrium model.
4. Full nonlinear stochastic original complex-field continuum phase reduction (with no polar cutoff substitution), noise regularization removal and long-time/large-ring universality including defects. The diagonal polar-cutoff convergence is finite-time, smooth-noise and in probability.

Overall: 69 cumulative scoped entries (64 inherited + 5 new). The unrestricted research goal remains OPEN. Checks of byte integrity and local algebra do not independently certify all analytical proofs. No claim of 100% theoretical closure is made.
