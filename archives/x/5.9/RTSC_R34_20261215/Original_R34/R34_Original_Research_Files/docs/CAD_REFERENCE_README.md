# Editable engineering drawings

- `cad/r29_kelvin_four_probe.svg`: galvanically distinct source HI/LO and voltmeter HI/LO, no installed sample, two insulated lead circuits.
- `cad/r29_station_architecture.svg`: bench-level force, sense, normal-copper magnetic and thermal loops.
- `cad/r29_carrier_isolation.svg`: vacant reference four-contact carrier with 40x25 mm envelope. The actual sample contact lithography is not specified.
- `cad/r29_swap_coupler.svg`: insulated two-layer A_IN/B_OUT and B_IN/A_OUT permutation; no electrical junction at crossing.
- `cad/r29_helmholtz_analytic.svg`: ideal geometry and axial field.

These vector drawings are generated from the `src/r29_device_figures.py` authoring source and are editable in vector software. **They are not manufactured PCB files**, KiCad electrical-rule-check outputs, or approved machining drawings; sample-dependent metallization and isolation specifications must be supplied before fabrication.
