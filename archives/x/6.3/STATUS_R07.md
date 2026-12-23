# BQED–GTSM R07 — 2026-12-12 KST

## CLOSED within the specified point-Coulomb model
- R06 ZIP original: 126 SHA-256 entries verified. Loose R06 README had a checksum mismatch; the original ZIP, not loose files, was the source.
- Orthogonal nuclear trace-force comparison: exact cross term zero for the radial trace terms with full two-coordinate free resolvent. Leading squared coefficient halved relative to the old triangle bound at identical parameters. Exchange-odd Coulomb lower comparison sharpens kinetic splitting.
- Compact inverse spectral measure, 182 interval feature constraints, 1451 rational proof nodes, 28 continuum dual certificates. R07 finite-mass He-4 triplet Bethe logarithm [3.413376375292, 5.882137705003], width 2.468761329711 (24.70% lower than refined R06). All frozen dual coefficients rechecked without numerical LP. Eight fixed-point logarithm cross-checks passed. Inherited R06 matrices not independently rebuilt.
- Helion 1078-term frozen continuum certificate and independent replay PASS: E3 in [-2.174832315090,-2.174832306088] Ha, central rounded masses. Spin-free nonrelativistic isotope difference [53837.170476251159,53900.105446073947] MHz; not the total experimental isotope shift. Mass-box sensitivity upper 0.000279382 MHz under stated one-standard-uncertainty half-widths, not a guaranteed confidence interval.
- H2 Hilbert-valued trace modulus and finite nuclear charge expectation theorem; any nonnegative spherical distribution with central rms radius gives full neutral static NR shift [0,153.293978] MHz. Illustrative uniform sphere first-order ionization correction [-3.625800,-1.602802] MHz; neutral first-order contact error <0.937049 MHz. This is not a physical charge profile determination or a bound on higher-order polarization.
- Selected static nonrecoil m alpha^5 expression evaluated on finite-mass reference: [82520.333717,127158.744542] MHz (width reduced from 59202.829899 to 44638.410825 MHz). Not a complete finite-mass QED correction.

## Rejected improvement / retained certificate
- Exact weighted Hardy residual alternative proved and evaluated, but did not improve Temple bound. Full rational weighted moments retained.
- Dense degree-32 proposal terminated by memory limit (cgroup OOM). Memory-reduced retry completed 3128-term exact continuum certificate, but variance upper 4.525918677353249e-9 Ha^2 was much larger than the R06 5.848498880572405e-11. The new interval with beta=-2.071 was wider; the R06 He-4 interval [-2.174930191273,-2.174930190709] Ha remains authoritative. Width 3.710941731162 MHz. All new trial and negative execution records retained.

## OPEN / PARTIAL
- A sufficient Bethe-logarithm width even if all 0.4772 MHz historical discrepancy budget allocated to it is at most 2.648873e-5. Current width 2.468761329711; not a precision spectroscopy computation.
- Nonrelativistic He-4 energy width remains about 7.78 times historical 0.4772 MHz discrepancy. Existing pair correction width about 0.480732 MHz. Full high-order QED, radiative recoil, matched nuclear structure and polarization, uniform renormalized kernel construction, and physical anomaly NOT CLOSED.
- No claim of originality priority, empirical fit, new interaction, or peer-reviewed validation. Literature comparison is to the reported 2025 experimental/theory discrepancy and 2019 Bethe-log precision. Current study is a model certificate, not a new spectroscopic experiment.

## Execution
Local Python exact rational/integer arithmetic and local SciPy/NumPy floating proposals. No new external solver, GitHub Actions, Deepnote, or repository mutation. Historical external records preserved. Reproduction uses archived exact coefficients and matrix intervals. Numerical proposal accuracy never substitutes for interval proof. No physical apparatus required; computational blueprint extended by continuum dual and isotope/nuclear comparisons.

- Final PDF: 59 A4 pages, three LaTeX passes, all pages rendered; no overfull boxes, undefined references, or rerun warnings.
