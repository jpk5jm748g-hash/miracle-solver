# Quantum Magnetoreception R12 — 3 December 2026 KST

## Authority
R11 cumulative archive SHA-256 f61070a506a92bbcf123f1ee570a0cf947e3c4ceca3c301a11303e14bf0113aa matched the preceding external manifest. All entries in R11 internal SHA256SUMS passed before modification (r12_prior_integrity.log). R11 status and checksums retained as historical documents. Prior source, inputs, results, certificates and logs retained; manuscript PDF/source updated in place. R12 comprises 74 A4 pages. Final compile had no undefined references, fatal or overfull warnings. New pages and the two-sheet blueprint rendered and inspected. Inherited author and affiliation not independently authenticated.

## R12 results
- Exact circular-filament continuum magnetic bound: 3.123 nT maximum difference from center on the entire 10 mm ball at <=130 uT center field. Rational Cauchy-tail and square-root coefficient checks PASS. Excludes actual lead and connection fields, wire cross-section, hardware, environmental gradients and dimensional errors.
- 600 turn centerlines, 4169 grid points. Maximum sampled relative operator error 3.0293996e-6, or 0.393822 nT at 130 uT. Single filament independent Biot-Savart quadrature difference 1.57e-20 T/A. Floating calculation only for these comparisons.
- Three-axis DC gains 359.6665/321.1315/290.0548 uT/A. 130 uT drive currents 0.36145/0.40482/0.44819 A. At 0.5 A with 5 K/W per coil and 25 C ambient, temperatures 43.86/46.30/48.80 C and hot coil-pair plus shunt resistances 31.53/35.45/39.43 ohm. 25.85 W total copper+lead power at simultaneous maximum currents. 12 linear corner tests and 6 saturated ramp cases: max requested voltage 19.71684 V; tiny simulated current overshoot about 1.23 uA; independent hard limit required. 0.5 A/s ramp and 0.1 s hold. No actual power-amplifier thermal or stability qualification.
- Uncompensated assumed thermal expansion yields 61.843 nT drift at 130 uT. 8 nT total error is a qualification target, not achieved hardware accuracy. Ideal combined quantization half-step 0.26831 nT; additional budgets not demonstrated. For R7 exact 36-dimensional proxy under total 8 nT error per state, guaranteed contrast magnitude >0.0005094132 (0.05094132 percentage points). Full model is distinct.
- 12 reduced model spin solves; max probability ledger error 2.665e-15, Euclidean residual 2.516e-14; R7 contrast reproduced within 7.4e-16. 9 RF perturbation cases with analytic remainder; linear-solve error not independently interval certified. 100 nT RF ideal coil current 6.673 mA peak, resistor drop 6.673 V peak; no parasitic RF network simulation.
- Endpoint optical design uses assumed 100 nW per channel, QE 0.65, gain 0.25/unit yield, 10 Mohm and 15.9 pF. Modeled 1 s per-state SNR 8.445 at reduced-proxy lower bound and stated independent Gaussian drift/noise; 100000 synthetic trials (seed 12026), zero wrong signs. Not an experiment or empirical zero-error guarantee. A separate fast optical path is mandatory.
- Design drawings, reference BOM, acceptance matrix, input JSON, grid CSV, simulation code/logs, exact certificate and full cumulative manuscript supplied. Reference design only, not fabrication-ready production PCB/CAD. Actual circuit components, site calibration, field background, heating, EMC, optics and biological interventions not validated.

## Closure status
CLOSED for the stated ideal finite-pack geometry, its exact continuum field bound, reference lumped equations, reduced spin field tolerance, RF expansion, and stated simulated cases. OPEN for full original-lifetime 3456-dimensional contrast sign; unchanged R11 exact interval [-0.187423,0.187040]. No new order-four/full Liouville run. OPEN: 14-nucleus native dynamic tensor time series and original reproduction; 2025 DOI 10.1021/acs.jpcb.5c01187 publication and 2026 Biochemistry perspective checked, no authenticated full time series acquired. OPEN: actual manufacture, measured field/RF/noise and molecular-cellular-neural-behavioral causal validation; source file reconciliation remains open. No native-protein or animal measurements were made. Overall NOT CLOSED. No specialized external solver, GitHub Actions or Deepnote was used; ordinary local Python numerical work and integer/rational arithmetic only. No external upload or new external solver log.

## Reproduction (run from archive directory)
```
sha256sum -c SHA256SUMS.txt
python r12_design.py --blueprint
python r12_design.py
python r12_cross_scale.py
python r12_exact_ball.py
python r12_rf_readout.py
python r12_circuit_sheet.py
pdfunite r12_blueprint.pdf r12_circuit_sheet.pdf r12_blueprint_full.pdf
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
R12 original inputs selected as engineering assumptions; numerical results depend on Python/NumPy/SciPy versions recorded in outputs. The exact field certificate uses standard-library Fraction and integer square root. Earlier algorithms and frozen candidates remain available in archive, including historical failures and correction logs. Hashes refer to distributed artifacts; re-running numerical code/logs and PDF compiles changes their bytes. Initial R12 script syntax and integer-coordinate array dtype errors were corrected before final simulations; no failed numbers used. Thermal baseline 20 C resistance was corrected to include 25 C ambient prior to final control and thermal outputs. The first circuit sheet had text collision and was adjusted prior to final render.
