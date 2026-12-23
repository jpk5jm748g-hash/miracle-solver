# NAT R07 cumulative release
Negative Absolute Temperature, Population Inversion, and Resource-Complete Inverted Thermodynamics.

Authority: NAT_R07.pdf / NAT_R07.tex. Historical R01–R06 derivations, verification scripts and data retained from the verified R06 ZIP. This slim archive omits superseded complete PDFs and LaTeX sources; original previous archives remain the authorities for historical manifests. R07 has no supplementary-paper dependency. All new circuit inputs are design assumptions, all numeric data model-generated. The reference transmon is effectively inverted on its first transition, not globally at negative Gibbs temperature.

## Replay (ordinary local Python)
Use Python 3.13.5 and requirements.txt; OPENBLAS_NUM_THREADS=1 recommended. From this directory:
```
python design_r07.py
python run_r07.py
python refine_r07.py
python crosscheck_r07.py
python blueprint_r07.py
python thermal_r07.py
python plot_r07.py
python verify_r07.py
latexmk -pdf -interaction=nonstopmode -halt-on-error NAT_R07.tex
```
`run_r07.py` uses a rounded checkpoint of the actually executed pulse and dwell optimization (the pulse optimizer hit its iteration cap). Running `simulate_r07.py` directly attempts the longer search; the final replay avoids the original timeout. Runtime and floating-point results can vary across versions. Files `optimization_attempt_r07.log`, `replay_r07.log`, `refine_r07.log`, `crosscheck_r07.log`, `thermal_r07.log`, and `validation_r07.log` contain actual executed outputs. No external job claimed. The inherited optional workflow is a historical unexecuted recipe, not a record of external verification. `SHA256SUMS.txt` covers current release payload; verify before replay, since regenerated PDFs and floating data may differ.

## Engineering artifacts
- `device_blueprint_r07.pdf/.svg`: circuit schematic, lumped design targets.
- `BOM_r07.csv`, `CONTROL_SEQUENCE_r07.csv`, `ACCEPTANCE_r07.md`: engineering handoff inputs and gates (not fabrication release).
- `design_r07.json`, `hardware_r07.json`, `simulation_r07.json`, `refined_r07.json`, `crosscheck_r07.json`, `thermal_r07.json`, `validation_r07.json`: circuit, dynamics, tolerance, thermal and numerical checks.
- `waveform_r07.csv`, `sweep_r07.csv`, `simulation_summary_r07.pdf`: executed-model trajectories and comparison.

See STATUS.md for exact scope and remaining blockers. No physical material measurements, layout extraction, microwave/flux line characterization or fabrication asserted.
