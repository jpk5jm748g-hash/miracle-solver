# BQED–GTSM R03 status — 2026-12-01 KST

## Certified results (scope-specific CLOSED)
- R01–R02 mathematical derivations, source code, frozen inputs and logs preserved in the cumulative manuscript and archive. Historical R02 ledger: STATUS_R02.md.
- R03 analytic spectral isolation: second min-max value >= -67/30 Ha in spatially symmetric L=0 sector and >= -17/8 Ha in antisymmetric L=0 sector, by positive rank-one Coulomb comparison. Finite nuclear mass included.
- R03 exact rational continuum residual energy certificates, four headline intervals: see Table 5 of manuscript (section 15) and he_r03_*_residual.json. Frozen integer trial coefficients, exact Rayleigh values and variance bounds stored. Representative separate 203-term triplet re-evaluation PASS (verify_r03.log); all reported enclosures passed exact arithmetic on initial construction. All frozen cases can be rechecked using verify_r03_frozen.py.
- Stronger trace/graph error transfer and finite-part Araki–Sucher bounds, including finite mass. Exact zero pair contact in exchange-odd S sector. These are broad exact-state enclosures, not precision estimates.
- Contact sum rule, interacting fractional 36/25 spectral moment bound, positive spectral tail and real Bethe logarithm bounds for all four helium states. Numerical bounds in observables_r03_results.json, outward 12-place rational endpoints. Downward spectral contributions allowed in triplets; no decay-width claim. No published helium logarithm inserted in the calculation.
- First-order fixed-nucleus singlet Breit–Pauli envelope [-33,40] for E^(4), and selected nonrecoil m alpha^5 matched envelope [-259107,200961] MHz. The broad envelopes are not precision predictions.
- Block-resolvent perturbation and Neumann tail bounds proved for explicitly specified regularized operators; NOT a complete QED kernel certificate.

## Remaining OPEN
1. Precision interacting helium Bethe logarithms: full vector response basis and tighter high-energy asymptotic control. Current broad bounds contain literature values but are not competitive.
2. Higher-order matched relativistic and radiative terms including complete m alpha^6 and beyond, radiative recoil, nuclear polarization/structure; total truncation and input uncertainty not bounded.
3. Actual matched cutoff kernel bounds, uniform renormalized continuum limits, infrared resonance treatment, all-orders universal relativistic few-body theory.
4. Triplet experimental discrepancy 0.4772 MHz is not resolved. Finite-mass triplet nonrelativistic interval width alone ~5946.19 MHz, over four orders larger. No fitted correction or exotic particle introduced.
5. Literature priority and independent peer review not established.

## Execution and limitations
- R03: local standard Python (exact Fraction, symbolic polynomial moments, floating SVD for trial proposal only). No external specialist solver was necessary for these calculations; no GitHub execution/upload or Deepnote execution claimed. Historical solver logs preserved. No GitHub state changed.
- 525-term singlet proposal reached local execution limit during exact residual certification, excluded. The 308-term finite-mass triplet observable calculation also reached the limit; the completed 203-term trial is used for those observables. The 308-term energy certificate remains valid. Runtime failure not counted as proof or PASS.
- Current manuscript 35 A4 pages, compiled with pdfLaTeX; 35 pages rendered and contact sheets inspected. No overfull boxes or undefined cross-reference warnings in final log; harmless hyperref PDF bookmark math-token warnings remain.
- Universal research goal: NOT CLOSED.
