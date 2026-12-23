# Quantum Magnetoreception R13 — 12 December 2026 KST

## Authority and preservation
R12 cumulative archive SHA-256 603a3f9bfdbf6211a570493b23c3aeddfddba2a1fc0891ff556673cd80d133c5 matched the prior external manifest. All 228 entries listed in R12 internal SHA256SUMS passed. The separate mounted R12 PDF SHA-256 c9e3f8961cd2eafc97256fe0f6dcab6dcd6e15b4421a2805622f2ad4501ffdea did not match the archived PDF hash ed811659c459b75b28b5e286617c0d891d348665009b7986da3f6f4872691673. The verified ZIP manuscript was the authority. R12 status and internal manifest retained historically. Prior sources, data, certificates, drawings, and logs preserved; cumulative manuscript source and PDF updated. Inherited author/affiliation not independently authenticated.

## New results, R13
- Exact outward-rounded rational solid-harmonic and Gegenbauer tail certificate, 600 circular filaments. R12 nominal geometry new bound 0.5057991 nT. Finite-pack spacing tuned to 250.007, 280.006, 310.006 mm (rounded micrometer values), nominal bound 0.4920264 nT at 130 uT, 10 mm sample radius. Common/differential uncertainty and rigid-axis tilt model: 50/2 um and 0.1 degree give 1.2376665 nT. All are ideal circular centerline bounds, not measured coil tolerances.
- Exact mirrored harness derivative theorem; 3.6956197 nT sum given explicit signed path length/separation and inversion constraints. Harness geometry is a design/acceptance envelope, not a complete routed CAD or verified manufactured path. Allocated total static field 7.9332862 nT; required calibration matrix 3 ppm, probe/offset/drift 0.28 nT, ambient/frame/finite-conductor/mirror residuals and other allocations must be measured. R7 36-dimensional proxy magnitude lower bound 0.0005430369788 under this budget only. No full-model substitution.
- Component candidates AD5791, OPA189, OPA548, ADA4530-1 from manufacturer public specifications. Exact quartic Routh certificate for declared finite-pole behavioral model, 192 linear corners; 24 voltage-clamped ODE reversals; worst requested slow-ramp voltage 20.925565 V; maximum mean coil temperature 51.853912 C at assumed 4 K/W, 30 C, 0.52 A. During-ramp error several mA; read only after settling. No actual stability or thermal FEM claim.
- Passive mutual inductance energy bound 56.048543 mJ at trip (18.734394 mJ uncoupled); ideal isolated dump raises 27.54 V maximum rail to <29.187 V with minimum 1200 uF. Trip interruption, reservoir ESR, clamp voltage, rail absorber, real SOA and hotspots remain open.
- 768 lumped RF corner calculations; maximum 7.009869 V peak source for 100 nT primary; one modeled coupled DC loop contributes up to 1.142899% secondary field. Distributed resonances and full three-axis transfer matrix open. High-frequency RYDMR 100 MHz requires separate approximately 3.57 mT stage, not implemented here.
- Optical TIA initial 32 corners had 26.0701 deg minimum grid phase margin. Added 150 pF nominal C0G; 32 new corners minimum 61.2568 deg; exact two-pole envelope phase margin >50 deg. No vendor macro-model/PCB/leakage certification. Preserve original failure. Endpoint channel is not a fast optical detector.
- Full original-lifetime 3456-dimensional proxy: 208128 retained third-order support and 1227168 complete residual coordinates. Four 150-iteration CG corrections stopped at iteration cap, not tolerance; candidates only. Exact integer residuals, rational full dissipative metric and Hamiltonian perturbation bounds give contrast [-0.1847537296799084,0.18440824554246155]. Independent frozen-input recheck (same exact certification algorithm, no floating solver) reproduces all rational forms and endpoints. Width 1.42% smaller than R11, still includes zero. No fourth-support/full Liouville solve and no sign claim. Prior short-time proof retained.

## External solver and empirical boundary
GitHub private Dr repository metadata confirmed visibility private and push permission. No direct new-run workflow dispatch or private free-quota check is exposed by the available connector. No workflow run or upload occurred; no commit SHA, Run ID or Artifact ID exists for R13 external execution. Prepared private workflow requests 400-day retention (repository policy may limit it). Behavioral ngspice decks and YAML were NOT executed. No Deepnote. Local ordinary Python numerical calculations and rational/integer arithmetic only. Actual vendor SPICE, production CAD/PCB, FEM, EMC and measured qualification remain OPEN. No real hardware, protein, neuronal or animal observations. The 2025 14-nucleus dynamic paper and 2026 literature were checked; complete authenticated original native MD tensor time series was not acquired. Prior behavioral file disagreements remain unresolved. No biological causal identification. Overall NOT CLOSED.

## Reproduction (in this directory)
```
sha256sum -c SHA256SUMS.txt
python r13_field.py
python r13_matching.py
python r13_hardware.py
python r13_tia_compensation.py
python r13_protection.py
python r13_full_metric.py 150
python r13_verify_frozen.py
python r13_blueprint.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
Floating recomputation and PDF compilation may change binary bytes and timings. Exact certificate verification can be run directly on the frozen R13 candidates without rerunning the floating solver. See r13_environment.json, source logs, input JSON/CSV and historical records. The 3-sheet blueprint is an engineering reference with acceptance gates, not a fabrication release. No unpublished research was transferred to a public repository.
