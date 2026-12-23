# R12 electrical qualification addendum — engineering review only

Retain R11 GDSII, six cells and R10 active-layer epitaxy. No mask or production release. The new item is a driver/interface qualification sheet, not a process-qualified layout.

## Cross-section and interfaces
- Top isolated contact → cap → cascade stack → bottom isolated contact → heat spreader. Preserve open dielectric sidewalls and passivation; no conductive bridge.
- Center-fed top stripe and uniform vertical linear conductance are the model used to certify the longitudinal current-crowding requirement. The actual transverse distribution and nonlinear differential conductance require extraction.
- Before powered optical testing: continuity, insulation, sheet resistance, differential vertical conductance over the full voltage/temperature interval, 4-wire contact resistance, and short/void checks. Stop if the conservative R_s*g limit in data/r12_certificates.json fails or if g becomes negative. A positive g alone does not bound a full 3D contact.

## Driver architecture (review, not hardware qualification)
- Isolated regulated DC supply, hardware current-limited pulse switch, terminal voltage clamp, four-wire sense, current measurement, latched overcurrent/overvoltage/overtemperature interlock and shielded return. The pulse generator and sense/limiter must be characterized with a dummy load first.
- Initial review envelope 100 ns/1 ms. R11 primary current guards: THz 0.1169616 A at 20 V; mid-IR 0.9328176 A at 35 V. Both are model-based ceilings, not setpoints or verified safe operating limits. Begin qualified testing below these ceilings only after the source/thermal gates pass. Invisible IR/THz output requires enclosed optical path, suitable detectors and laser-safety controls.
- Allow 2.5% each of the nominal terminal pulse energy for capacitive/inductive storage in the ledger. The derived C and L are upper allocation targets, not measured parasitics and not protection-device part selections. Spatial deposition of stored energy and switching overshoot require independent bounds.
- Do not infer lasing, optical output, WPE or lifetime from electrical or thermal eligibility. No measurements or fabrication occurred.
