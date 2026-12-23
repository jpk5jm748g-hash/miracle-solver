# R07 reference cell: engineering acceptance gates

| Gate | Pass criterion / target | Evidence status |
|---|---|---|
| Circuit matrix | Positive definite C; target transition frequencies 5.5 / 5 GHz; exchange 5 MHz | Numerical pass, no extracted layout |
| Quantum pulse | Four-level model pS1 > 0.99; total post-transfer leakage < 0.001 | Numerical pass |
| Exchange | Model pB1 > 0.99 at nominal control; >=0.985 at sampled combined corners | Numerical pass only; continuous robust certification pending |
| Dynamics crosscheck | Refined 4/5-level and beyond-RWA 4-level eta difference <1e-5 | Numerical pass |
| Energy ledger | Residual <2e-8 h GHz across principal stages; explicit reset energy | Numerical pass, ideal reset endpoint |
| Coherence | T1 >=100 us; Tphi >=150 us over tuning range | Assumed input; spectroscopy/relaxation measurement pending |
| Readout | Target Purcell rate reduction >=10x and calibrated leakage discrimination | Specification only; filter transfer function pending |
| Thermal | Measured stage parameters and allocated heat load; compare to explicit assumed envelope | Scenario only; actual cooling and dissipation location pending |
| Fabrication | Foundry stack, mask, junction critical-current variability, full-wave EM and packaging signoff | OPEN; no process data supplied |
| Controller | Measure incident/reflected line power, net recoverable work, DC output, readout and fridge costs | OPEN; signed quantum work is not collected electrical work |
| Negative temperature | Measure level populations, coherences, higher-level leakage and equilibration; report transition-specific inversion | OPEN; transmon is not globally bounded |
| Same resources | Direct-charge comparator and mediated design measured at same duty cycle and inputs | Model comparator complete; actual advantage not shown |
| Independent validation | External independently run solver using documented geometry and parameters; raw logs | OPEN |

These targets are design decisions and are not measured or formal worst-case acceptance certificates. Do not release to fabrication until open gates are resolved.
