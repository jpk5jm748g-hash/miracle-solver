# FQE V2 — final audit | 2026-11-28 KST

**Overall target: NOT CLOSED.** All five V1 outstanding categories were advanced in this revision. Local theorem closure refers only to the hypotheses stated in the paper; neither universal full-QED microscopic completion nor physical 100% system efficiency is certified.

## Local mathematical results

1. Maxwell/Dirac: CLOSED for an ideal positive nondispersive dielectric slab, exact even TM eigenfield, boundary matching and one-photon normalization; projected collinear free spinor vertex and finite profile overlap bound. Formal periodic cell design satisfies the specified point-model pulse area and recoil ratio simultaneously. Not a full curved ring or gauge-consistent physical electron confinement proof.
2. Multimode/collective/radiation: CLOSED for state-resolved unitary and CPTP residual estimates, mixed-sign gapped-block extension, orthogonal spectator-vacuum residual, exact resonant-spectator counterexample (P_middle <= 1/2), packet RMS bound, Gaussian-regularized T3 Coulomb operator estimate, and prescribed classical trajectory radiation bound. These do not certify a point-charge cutoff removal, dense-beam stability, material spectra or a Markov limit.
3. Finite loss: CLOSED for isolated pair with constant independent amplitude-loss channels, infinite-time useful output probability, unique optimal external linewidth for positive electronic loss, detuned formula, conditional output-mode channel, and optimized finite-regulator sufficient error bound. The illustrative Lambda/delta=1e-9 gives target probability >=0.99997994 in the stated bounded model with cutoff M=36. Actual device rate values, pure dephasing, time-varying controls, and continuum matching remain open.
4. FEL/energy: CLOSED for ideal independently isolated pair cascade (zero ideal exchange-switching work, endpoint ratio 1-K_N/K_0), and exact constrained optimum for the stipulated phase-locked reduced FEL ODE with prescribed field, fixed transverse momentum, length, and maximum wave number. No self-consistent FEL optical gain or wall-plug attainment proof.
5. Metrology: CLOSED for defined two-path qubit QFI, optimum quasistatic spatial frequency with Gaussian uncertainty, and Ramsey interrogation-time optimum for specified visibility/dead time. Real semiconductor contrast, noise, sample damage and instrument resolution are unverified.
6. Numerical verification: CLOSED for the nominal scalar model upper-sector infinite-ladder P1 enclosures at all 32 V1 scan points. The exact rational pre-display probability interval width is <4.024e-12; spectral state-error bound <1.164e-41; analytic state-norm cutoff upper bound <=8.40993e-13. Decimal endpoints rounded outward. Other V1 numerical diagnostics and V2 design/ODE/quadrature examples are not interval-enclosed.

## Actual execution

- verify_v2.py: PASS, 32 rational spectral enclosures; 4 independent output-flux quadrature checks (absolute disagreement <1e-8); slab boundary residual and reduced FEL/metrology evaluations.
- design_v2.py: PASS, 2 formal periodic pulse designs. At 100 eV: artificial n=60, W=6.573 nm periodic length, L=0.61024 mm. At 200 keV with n=2: required L=71.7108 m for target ratio 0.002 in the same point model. These illustrate feasibility constraints, not fabricated apparatus.
- plot_v2.py: PASS. V1 scan, data, and log preserved from archive; no new V1 execution claimed.
- PDF: 34 A4 portrait pages; 24 references, 4 figures, 7 captioned tables. Final latexmk build completed; no overfull/underfull box or compiler warning in final log. All pages rendered, contact sheets inspected across revisions, final text bounds checked; no clipping detected. Caption and table remain together. No independent reproduction or peer review.
- No external solver run. User's specified external-solver route is Deepnote for a future solver-needed stage; the present proofs and computations were local.

## Blocking physical obligations

- Specify and validate causal dispersive material, finite actual geometry and full normalized Maxwell spectrum, electron transverse confinement/trajectory, spinor coupling, supports and losses. Selected 200 keV n=2, 1 mm baseline slab fails g/delta=14.2312 and gT=0.155866; formal n=60 cell is not a validated physical alternative.
- Derive gauge-consistent projection from the physical interacting theory, with controlled UV/IR/continuum treatment, finite beam correlations and material/reservoir spectral measures. Bound actual spectator channels, space charge, radiation and dephasing.
- Simultaneously demonstrate feasible recoil isolation, packet preparation, pulse area, output coupling, finite latency, switching/control cost and the full energy ledger with measured or validated parameters.
- Establish self-consistent beam-wave FEL taper, stability, field evolution, transport, seed energy and all losses. Reduced example yields 6.70352% beam extraction under chosen constraints; not a universal efficiency or an experiment.
- Verify instrument contrast, damage, detector response and manufacturing tolerances; model local precision is not demonstrated imaging resolution.

The arbitrary illustrative parameter choices are expressly disclosed in the paper. A universal device optimum without a feasible physical class and its resource constraints is not mathematically specified. No empirical performance, lossless hardware, or general continuum proof is fabricated.
