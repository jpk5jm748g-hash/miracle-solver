# BQED–GTSM R04 — 2026-12-02 KST

## CLOSED (model-specific)
- Exact packed integer polynomial multiplication and rational differential-numerator comparison: 20 + 4 tests passed, respectively.
- Five frozen exact continuum residual certificates independently rechecked: 525-term singlets (infinite/finite mass), 615-term triplets (infinite/finite mass), and 1078-term finite-mass triplet.
- Finite-mass triplet energy in [-2.174930209377,-2.174930190649] Ha; width 1.8728e-8 Ha. Fixed-nucleus singlet energy in [-2.903725910720,-2.903724350746] Ha. Nonrelativistic point-Coulomb model, not an all-orders QED energy.
- Rank-two triplet odd-parity dipole gap H >= -43/20 Ha; exact rational positivity test passed. Finite-mass refined response spectral gap >= 0.024930190649 Ha.
- Current inverse spectral moment, improved form-distance and trace estimates, inverse-square-root high-energy force bound and positive-channel Bethe-logarithm enclosures. The five cases are in observables_r04_results.json; all calculated without a tabulated helium Bethe logarithm. Pair-contact vanishing for the spatial exchange-odd state remains exact. The refined finite triplet Araki–Sucher error upper bound is 0.109398289244.
- Rational response enclosures at k=1,10,100,1000 and nonrelativistic mass sensitivity in response_r04_results.json.

## OPEN
- Precision interacting Bethe logarithm and integrated certified vector response. The finite triplet interval [2.708513515683,9.393621807262] is a broad enclosure, not a precision value.
- Independent complete higher-order relativistic/radiative/recoil matching (m alpha^6, m alpha^7 and beyond), nuclear polarization and structure, interacting cutoff-uniform renormalized QED continuum limits. No all-order remainder bound.
- Helium triplet ionization-energy discrepancy 0.4772 MHz: the refined nonrelativistic energy width alone is about 123.2244 MHz, roughly 258 times larger. No fitted offsets or novel force introduced.
- Universal theory NOT CLOSED; novelty priority and external peer review not established.

## Execution
- R04 local standard Python integer/rational arithmetic, NumPy/SciPy proposal eigensolver, symbolic cross-check. No external specialist solver needed; no new GitHub or Deepnote runs or repository changes. Earlier solver logs are historical only.
- Floating proposals are not certificates; all five accepted energy intervals were separately recalculated from frozen coefficients. Logs: verify_r04.log, verify_r04_extra.log, dipole_gap_r04.log.
- R01–R03 source derivations and data retained; historical status and README retained. Only R04 manuscript PDF and LaTeX are included in the slim archive, not duplicate old editions. R04 manuscript compiled in A4, 41 pages. Final LaTeX log has no overfull boxes or undefined references.
