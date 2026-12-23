# EP R5 — cumulative authority status
Date: 2026-12-03 KST. Author designation retained: Han Jae Jun, Chungnam National University. **Overall NOT CLOSED.** All 59 R4 input SHA-256 entries verified before extension. R4 status, manifest, scripts, figures and external raw archives retained; only one cumulative authority PDF. R1–R4 derivations retained in source, not newly independently peer-reviewed.

## Exact new results (specified model classes)
1. Full-space Maxwell–Drude PEC cuboid: all transverse and longitudinal electric-current blocks accounted for; no static magnetic harmonic block in the chosen simply connected physical energy space with zero magnetic divergence and normal trace. Unique lowest frequency, squared frequency gap ratio 25/13, order-three Jordan block isolated in the normalized disk |s+1| <= 1/2. Uniform whole-space contour resolvent bound 183. Uniform real bounded perturbation retuning for norm <= 1e-12 in fixed domain and normalized energy space; rational checks PASS. This is not the open dielectric ring or the R4 torus's full spectrum.
2. Passive linear lumped loaded EP3: exact rational coefficients including effective shunt and series resistances, exact inverse design, observable third-order pole -1.875e6 s^-1, exact energy ledger, two-knob retuning over stated loss-rate interval. Nominal C=10 nF, L1=100 uH, Rp=6400 ohm, R1=12.5 ohm, L2=11.39772379441801 uH, R2(total)=62.509391435011274 ohm. Schematic and target ngspice deck included. No fabricated circuit and no professional target-deck execution asserted. Independent local expm and DOP853 tests PASS; max target errors 3.0663e-15 and 2.0402e-12; energy closure discrepancy 1.1103e-15 (floating checks, not interval proofs). Exact rational Jordan identity verified symbolically.
3. Classical equilibrium thermal variance kBT/C and ideal continuous full-state drift FI T/2 Tr(V^T Gamma^-1 V) for fixed diffusion and skew perturbation. Actual detector and quantum noise not certified.
4. Exact free-final-time optimal population transfer with unequal fixed diagonal loss and bounded coupling, arbitrary time-varying real detuning/complex coupling. Global attaining resonant constant coupling. At R1 rates 3gamma/gamma and coupling cap gamma, P*=1/(4e^2)=0.033833820809; full success not possible under that budget. No general constrained wall-plug or fixed-time Pareto frontier claimed.
5. Holomorphic determinant contour moments and winding criterion with explicit effective-penc​il error sufficient bound (1/100 entrywise in normalized companion model). Distinct stable poles can approximate a Jordan waveform on any finite interval, so raw time-fit residuals alone do not prove EP. Actual Schur reduction, radiation/PML validation and uniform error remain open.

## Actual external professional solver: GitHub Actions
Generic, non-target passive RLC benchmark with arbitrary standard component values; only generic workflow made public. Standard public Ubuntu 24.04 runner; ngspice-42, SciPy 1.11.4. PR 201, commit e17790560a7eac819e786119ab1694c02ae023b9, workflow blob 5d4193b6761ea0d96aa62b6e30edafc64ee1918f. Run 47101148426, job 144234946753: SUCCESS. Three cases (20,10,5 ns maximum step) produced 5236,5419,6679 actual time samples respectively; maximum error 5.80957324500797e-6 versus SI matrix exponential. Independent audit of raw traces via eigendecomposition matches reported errors to 5.251e-16. Artifact 15716225335 downloaded verbatim and ten-member ZIP passed CRC test. Included workflow matches fetched Git blob. No new target optical Maxwell run, no Deepnote, no paid runner requested, no public upload of cumulative paper or target design.
- https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47101148426
- https://github.com/jpk5jm748g-hash/miracle-solver/pull/201

## Remaining OPEN
- Actual 1550 nm dual-ring vector Maxwell geometry, measured material dispersion and ports, outgoing/PML resolvent validation, calibrated effective-pencil errors and isolated EP2. Earlier generic Meep data preserved, not a fabricated-device certificate.
- PEC cuboid real Drude material, wall loss, ports, fabrication, measurement and calibration. Ideal design selected as an alternative to the torus and dual ring.
- Actual circuit parasitic higher modes and component characterization, precharge/readout fixture, independent target SPICE execution and bench measurements. Real component values have not been selected by vendor or measured; exact netlist decimal values are approximate representations of rational equations.
- Real actuator slew/lag, joint energy-constrained noncommuting control, gain saturation, pump wall-plug budget, full many-photon active and quantum detector optimization. Universal unconditional efficiency 100% is not established. No external experimental or peer-review claim.

## Reproduce
```
sha256sum -c SHA256SUMS.txt
OPENBLAS_NUM_THREADS=1 python r5_verify.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
R5 script uses Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0, Matplotlib. Previous raw solver data retained. `r5_github_raw.zip` is original actual generic ngspice artifact, not synthetic traces. `r5_target_ep3.cir` is a prepared target input, not a claim of ngspice execution. `r5_verify.py` may regenerate figures and outputs; byte checksums should be verified before rerunning. Exact formulas and rational checks do not depend on floating diagnostic tolerances.
