# Materials certification and equipment protocol

**Author:** Mr.K  
**Release date:** 2026-10-13  
**Evidence class:** mathematical derivations, calculated geometry and unbuilt instrumentation reference. No material specimen or device is claimed.

## Physics and materials release gate

| Required proof/evidence for same identified candidate | Evidence in this archive | Certification |
|---|---|---|
| A chemical formula and fully relaxed atomic coordinates (CIF/POSCAR) at 0.1 MPa | None | NOT QUALIFIED |
| Born mechanical stability + full-Brillouin-zone phonon stability at pressure and temperature | Generic/model Hessians only | NOT QUALIFIED |
| Formation energy on a convex hull and metastability/kinetic barrier at 300 K | Example Arrhenius inequality, not a compound | NOT QUALIFIED |
| Material-specific electronic band structure, electron-phonon matrix elements, alpha2F and mu* | Parametric models only | NOT QUALIFIED |
| Vertex/gauge-consistent superconducting Gibbs state of the same interaction with ODLRO, rho_s>0 | Finite-cluster and projected reductions only | NOT QUALIFIED |
| Reproducible near-zero four-probe resistivity and current/field critical envelopes | No sample data | UNMEASURED |
| Independent bulk magnetization, reversible flux expulsion, Hall and contact controls | No sample data | UNMEASURED |
| Reproducible 300 K operation under ambient pressure and humidity/decomposition stability | No sample | UNMEASURED |

**Conclusion:** Circuitry and calibration calculations do not establish a 300 K ambient-pressure superconductor, and no fabrication of the unknown material can be released. The test bench is a proposal/reference; fabrication-ready specimen contacts are undefined until a real candidate exists.

## Supported instrument model verification

- **Keithley 6221 + 2182A**: manufacturer supported low-resistance Delta mode; 6221/2182A source/meter pair requires the specified RS-232 communication and Trigger Link synchronization, separate force and voltage cables. Actual instruction: https://www.tek.com/ko/support/faqs/how-to-configure-the-model-6220-6221-and-2182a-for-delta-mode
- **Lake Shore Model 475**: Hall gaussmeter; field probe calibration and orientation must be recorded. https://www.lakeshore.com/products/categories/overview/magnetic-products/gaussmeters-teslameters/model-475-dsp-gaussmeter
- **Lake Shore Model 336**: RTD and heater controller, includes four-lead PT100 readout. https://www.lakeshore.com/products/categories/overview/temperature-products/cryogenic-temperature-controllers/model-336-cryogenic-temperature-controller
- **Coil driver**: separate from sample current source; two insulated *normal copper* coils connected in series. Use over-current protection, overtemperature cutout, and verified shield/ground layout.

## Calculated but not measured magnetic fixture

Nominal pair R=0.040 m, axial centre-to-centre spacing R, 100 turns per coil, series current up to 0.5 A. Ideal central field 1.123970357 mT. Estimated copper winding length 50.265482 m, using an **assumed** conductor resistance 0.0535 ohm/m: Rseries=2.689203 ohm, V=1.344602 V, P=0.672301 W. Ideal Biot-Savart field variation within r<=5 mm and |z|<=5 mm: 0.04512% maximum relative axial departure. NOT a coil construction, thermal stability certificate or measured Hall map.

**Pre-run acceptance:** (i) continuity of both coils in series, (ii) measured resistance and impedance, (iii) commanded current verified on a calibrated shunt, (iv) zero current at interlock trip, (v) Hall-field calibration at x,y,z reference points in the ROI, (vi) temperature rise below site-established thermal design limits and no unexpected electromagnetic interference, (vii) mechanical/electrical isolation of heater, temperature probe and DUT force/sense signals.

## Four-terminal netlist acceptance

1. With no material installed, the four contact traces must be isolated from one another. The carrier geometry in the paper is a *reference board*, not a released sample contact mask.
2. With a traceable normal resistance standard, record +I, -I, +I readings at equally spaced times and use Rhat = (V1-2V2+V3)/(4I). Current controls and measured timestamps/settling must be logged. The variance formula requires independent equal-variance noise; real electronics may have correlated noise.
3. Record current compliance, cabling, thermoelectric drift, mechanical strain, contact condition, and sample heating. A null reading is only a confidence interval.
4. Record normal-metal control field dependence and magnetic hysteresis before introducing a superconductivity hypothesis.
5. Optional channel swap PCB: verify A_IN->B_OUT and B_IN->A_OUT continuity, and isolation between channels, with appropriate inter-layer dielectric withstand. Its crossing does not create a microscopic superconducting pi junction.

## Provenance of visuals

The only photo-like fixture rendering in the paper is **synthetically generated** and cropped to the empty-carrier mechanical view. It is **not** a photograph of a fabricated fixture or material. All other new technical figures are vector drawings or plots generated from explicit circuit/field equations. Genuine product photos and identity are accessible via official manufacturer URLs/QR links in the device atlas. No fabricated transport, SEM, critical current, susceptibility, resistance-temperature, or Meissner plots are supplied.

## Reproduction commands

From archive root:

```bash
python src/r29_device_figures.py
python src/r29_surface_bound.py
python src/r29_product_qr.py
cd src
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=.. paper.tex
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=.. -jobname=device_circuit_atlas device_circuit_atlas.tex
```

This recomputes new R28-R29 math/engineering results, vectors, atlas and cumulative PDF. Historic high-cost R01-R27 computational experiments are retained as outputs and original source, **not all independently rerun** during final publication editing.
