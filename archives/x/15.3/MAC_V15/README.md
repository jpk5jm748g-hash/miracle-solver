# MAC V15 — current cumulative authority (14 December 2026 KST)

**Preparation-aware global spin certificate and constructive gated capture. Physical closure remains NOT CLOSED.** V14 parent SHA-256 205/205 verified. The 84-page English manuscript replaces the older main PDF and source; earlier research data and evidence remain in the package. V13 geometry is a reference design, not a fabrication or operating specification. The V15 validation architecture is functional and does not release new physical hardware.

## V15 reproducibility

Verify the delivered files before regenerating any output:

```sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/preparation_global_v15.py
python code/collective_capture_v15.py
python code/loss_speed_v15.py
python code/plot_v15.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

- `results/preparation_global_v15.json`: exact integer sign/root certificate, rational brackets, preparation-dependent spin extrema and frozen transport audit.
- `results/collective_capture_v15.json`: exact analytical capture floor and numerical five-sector diagnostics.
- `results/loss_speed_v15.json`: universal loss-ceiling evaluations, 16 ODE checks and stoichiometric mass accounting.
- `data/physical_sources_v15.csv`: condition-tagged source audit and limitations.
- `figures/preparation_v15.pdf`, `figures/validation_architecture_v15.pdf`: new plot and functional validation diagram.
- `results/external_status_v15.json`: GitHub verification and reason no new private job was launched. No Deepnote or paid resource was used.
- `STATUS.md`: current and historical evidence ledger; physical gaps remain explicit.

Only exact polynomial/arithmetic and analytical theorem statements within their stated classes are closed. The ideal collective-contact construction is not a physically certified pulse sequence. The 2.89 mT full-domain result is not in the original coil operating certificate. No actual reaction or apparatus performance is asserted. Numerical files and rendered PDFs may vary in final bits or metadata on regeneration. Earlier README entries below are historical.

---

# MAC V13 — current cumulative authority (3 December 2026 KST)

**Reference design and executed reduced-order digital twin. Physical closure and fabrication release NOT CLOSED.** All previous source/data/evidence are retained; this version supersedes previous PDF and ZIP as the current cumulative authority. V12 parent SHA-256 164/164 matched. V13 paper is the new authority. The design reference is computational only (n-decane at the historical reference temperature is above its reported flash point); do not treat these drawings as released device/operating specifications.

## V13 reproducibility
From this directory, verify the archive BEFORE regenerating anything:

```sh
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/blueprint_v13.py
python code/digital_twin_v13.py
python code/transport_audit_v13.py
python code/geometry_safety_v13.py
python code/plot_v13.py
python code/blueprint_v13.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

- `data/design_v13.json`: design assumptions before simulation; `data/acceptance_v13.json`: revised protection timing and release conditions.
- `figures/reactor_blueprint_v13.pdf`: three-sheet vector computational design; `figures/digital_twin_v13.pdf` and `figures/curved_flow_v13.pdf`: executed diagnostics.
- `results/digital_twin_v13.json`, `results/transport_audit_v13.json`, `results/geometry_safety_v13.json`: numerical results; logs and compressed fields included.
- `experiment/verification_matrix_v13.csv`: evidence gates for physical release.
- `STATUS.md`: exact evidence classes and outstanding tasks.

New computations use local NumPy/SciPy and Matplotlib. No new specialist solver job, no Deepnote, no paid runner. Prior external results retained. The actual chemical parameters and full device multiphysics have not been certified. Reproduction of numeric files may differ in last bits and PDF metadata. Older README sections are historical, not the current authority.

---

# MAC V10 — cumulative authority (1 December 2026 KST)

V10 is the current cumulative PDF/LaTeX. V9 parent verified (137 hashes). Added exact vulnerable-product recovery, reflecting-shell spin transfer, pure-fluid static bubble and public H3 stationary diagnostic. All real target TS/IRC/SOC and physical performance limits remain unverified.

Reproduce new local results: `OPENBLAS_NUM_THREADS=1 python code/recovery_v10.py`. See `results/recovery_v10.json`, `data/physical_sources_v10.csv`, `results/github_saddle_v10.json`, `code/public_solver_v10.yml`, and `STATUS.md`. Public workflow run succeeded; no target-specific private-run charge authorized.

# MAC V9 — cumulative authority (30 November 2026 KST)

The V9 PDF/LaTeX is the current single authority. Earlier sections below are historical records.

The single `manuscript.pdf` and `manuscript.tex` retain V1–V3 and add V4. See `STATUS.md` for precise model domains and remaining physical interfaces. Historical results and scripts are preserved; no old PDF or ZIP is included. All simulations are synthetic or literature-parameterized model diagnostics, not newly acquired experimental data. Py–DMA is a photochemical spin reference, not a newly isolated synthesis product.

## Reproduction
Verify hashes before regenerating data; PDF metadata and floating-point diagnostics may vary by machine. Python 3.11+ with NumPy, SciPy, Matplotlib and RDKit (YAeHMOP-enabled build). From package root:

```sh
sha256sum -c SHA256SUMS
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
python code/benchmark.py
python code/acoustic_certificate.py
python code/full_spin.py
python code/interval_acoustic.py
python code/driven_md.py
python code/py_dma_quantum.py
python code/bubble_energy.py
python code/spin_verified.py
python code/molecular_handoff.py
python code/coupled_reactor.py
python code/validate_experiment.py --self-test
python code/validate_experiment.py experiment/measurements_template.csv
python code/certify_batch.py --self-test
python code/certify_batch.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

V4 `spin_verified.py` constructs exact dyadic blocks from exact decimal constants, checks integer residuals and bounds ordinary binary64 positive sums under the contract in the paper. It certifies the simplified equal-rate box, not all possible physical control protocols. `molecular_handoff.py` runs neutral RDKit/YAeHMOP and fixed-topology MMFF molecular dynamics. `quantum_inputs/` contains neutral XYZ files and eight **unexecuted** PBE0 single-point NWChem decks; independent DFT engine unavailable here. Diffuse functions and open-shell states require validation. The deck inputs are not claimed to be tested on NWChem; they are prospective. `coupled_reactor.py` solves an illustrative reversible isomer bubble with energy balance and a one-way periodic temperature field for a conservative ring transport model. This is not actual Py–DMA chemistry or a validated three-dimensional multiphase apparatus.

## Experiment files
`measurements_template.csv` is the V1 prospective randomized factorial intake (paired arm contrast, uncertainty assumptions in manuscript). `calibrated_bounds_template.csv` is V4 exact-rational intake of simultaneous externally certified lower and upper bounds, with all material expressed on the same limiting-reactant equivalent basis and all exergy on the same apparatus boundary. Both templates are empty. The `NO_MEASUREMENTS` result is intentional; synthetic unit tests are not measurements. No 100% real yield or exergy certification is claimed. See paper for the finite/limiting loss budget, actual molecular parameters required, and scope of every certificate.

## V5 cumulative authority (2026-11-27 KST)

The single 32-page A4 manuscript incorporates V1–V5. Original V4 archive checksum entries were verified before modification. Added target: pivalaldehyde, an experimentally studied magnetic-field-sensitive product of di-tert-butyl ketone photolysis (Fischer 1983). The selected real reaction is separate from the Py–DMA spin benchmark. No experimental yield or solution-phase DFT is claimed.

New reproducible entry points (from the package root):

```sh
python code/real_target_v5.py
python code/product_reactor_v5.py
python code/control_optimum_v5.py
python code/product_metrology_v5.py --self-test
python code/product_metrology_v5.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The 19 NWChem PBE0 decks under `quantum_inputs/pivalaldehyde/` are prospective endpoint single-point calculations, not computed DFT outputs or a complete reaction path. Install and independently validate an appropriate quantum chemistry engine before use. The actual solvent, nonadiabatic kinetics, cavitation and three-dimensional transport still need calibration. The exact-rational control certificate is for the constructed finite-state graph only; see STATUS.md. `experiment/product_bounds_v5.csv` contains headers only. The metrology code does not validate measurement quality, and does not claim that a randomized experiment has been performed. A complete laboratory safety and hazard assessment is necessary before any physical work.

## V6 — 2026-11-28 KST

The single authority manuscript is the V6 PDF/LaTeX. V1–V5 source, numerical evidence and prior status are retained. V6 adds `data/physical_sources_v6.csv`, `code/physical_data_v6.py` (local, exact-fraction checks and floating-point property calculations), `code/deepnote_dft_v6.py` (external executed source), and JSON results. Run `python code/physical_data_v6.py` from any directory. The actual remote DFT run used PySCF 2.15.1 and RDKit 2026.9.2; reproducing its source requires those versions and a compatible numerical environment. The run source SHA-256 is recorded in `results/deepnote_dft_v6.json`. This JSON is a transcription of output energies and convergence flags; raw stdout includes coordinates in the Deepnote notebook. The physical literature ledger keeps conditions and uncertainty distinctions. No calibrated simultaneous magnetoacoustic experiment or full reaction surface has been certified.

## V7 — 2026-11-28 KST

The single authority is now V7. V6 archive was fully verified. New condition-tagged data: `data/physical_sources_v7.csv`. Run `python code/robust_bounds_v7.py` for the exact rational regression tests and decimal arithmetic. The new mathematical results are in section 25. `results/deepnote_submission_v7.json` records the remote jobs and exact hashes; both new electronic-structure jobs were still running at cutoff and the EOS submission was refused by the parallel quota. These submitted scripts are not new executed-result evidence. The original V6 completed DFT record is retained. No raw chemical measurements or calibrated joint magnetoacoustic experiment was supplied. See STATUS.md for exact limits.

## V8 — 2026-11-28 KST (historical authority)

The 44-page A4 `manuscript.pdf` and `manuscript.tex` supersede V7. All 117 entries in the complete V7 ZIP manifest were checked before editing. Both previously submitted electronic jobs completed successfully. Their selected numeric outputs and optimized pivaloyl coordinates are in `results/deepnote_recovered_v8.json`; the unchanged submitted scripts and run identifiers remain in the archive. The V7 `results/deepnote_submission_v7.json` is intentionally historical. The EOS run is still not started due to the parallel-run quota.

Run `python code/analyze_v8.py` for reproducible postprocessing, exact rate-box and discrete-flux regression checks, and exact-rational exponential sign checks. It verifies the source hashes, reads the recovered records, writes `results/rigid_scan_v8.csv` and `results/analysis_v8.json`. It does not rerun electronic structure or carry out laboratory chemistry. The physical registry is `data/physical_sources_v8.csv`. The exact rational endpoints of the regression are retained in JSON, and floating-point displayed values are not outward rounded. The pure-decane vapor pressure is from a published fit and a separately labeled conditional monotone bracket, not a new measurement; the acoustic data are at 333.15 K. See STATUS.md and section 26 for scope and remaining physics. Verify the current manifest before regenerating outputs.

## V9 — 2026-11-30 KST (current cumulative authority)

All 124 V8 manifest entries were verified. The V9 cumulative manuscript incorporates sharp finite-time recovery and spatial recapture theorems, a spin-only equilibrium energy bound, and an optical-recycling lemma. GitHub public standard runner tests for PySCF and CoolProp actually completed. See `results/github_solver_v9.json`, `results/github_eos_v9.json`, and the exact workflow `code/public_solver_v9.yml` (blob SHA d5f0f27ec1c9dcf9c1729412bf6af037f4214548). Public inputs are standard textbook water/OH and publicly known pure n-decane reference states; no unpublished study material was submitted to the public repository. The private reaction-specific Hessian diagnostic was prepared and syntax-checked only; do not treat it as an executed result. Remaining real molecular, cavitation, reaction-rate and device certification tasks are in STATUS.md.

```sh
python code/finite_horizon_v9.py
python code/radial_recapture_v9.py
# after restoring an appropriate private, authorized PySCF/geomeTRIC environment:
# python code/private_hessian_v9.py  # prospective, unexecuted; not a saddle/IRC calculation
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The exact numerical enclosures apply only to the illustrative finite-state model; the shell comparison is a floating-point diagnostic. The EOS values are correlation outputs, not new measurements. No exact unit physical yield, selectivity or efficiency is claimed.

## V11 extension (2026-12-02 KST)

- `code/spin_boundary_v11.py`: exact stationary matrix radiation formula, dark-space test and independent local finite-difference comparison. Run `OPENBLAS_NUM_THREADS=1 python code/spin_boundary_v11.py` (NumPy/SciPy).
- `code/acoustic_budget_v11.py`: pressure-square confinement and viscous cycle loss examples, using prior verified GitHub pure-decane EOS record. Run `python code/acoustic_budget_v11.py`.
- Results are in `results/spin_boundary_v11.json`, `results/acoustic_budget_v11.json`, and matching logs. The new results are model-specific mathematical/numerical checks, not experimental synthesis data.
- Build: from package root, run `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice. V11 compiled to 57 A4 pages. No standalone supplement.
- `STATUS.md` distinguishes mathematical closure, executed prior external solver work, and unfinished actual physical interfaces. No additional paid/private computation or public target-data posting was performed in V11.

## V12 — 2026-12-03 KST

The cumulative authority is `manuscript.pdf` (62 A4 pages) and `manuscript.tex`. The parent V11 manifest is verified in `results/v11_parent_manifest_check.log`.

New internal reproductions, from package root:

```
python code/blueprint_v12.py
python code/spin_control_v12.py
python code/effect_metrology_v12.py
```

The exact rational parts use Python's standard library, with NumPy for independent spectral cross-checks and Matplotlib for the vector functional architecture. The new primary-source input is the 22.72 G tert-butyl splitting. All additional rate and contact parameters are examples. The generated JSON/logs distinguish exact identities from floating comparisons; the experiment CSV is an empty intake schema. `code/private_hessian_manual_v12.yml` is an unexecuted private-only workflow template. Do not dispatch it without verifying free allowance, and do not publish unpublished data. It is an endpoint Hessian diagnostic, not a completed TS/IRC/SOC calculation. No new specialist solver was executed in V12. No physical attainment of 100% is claimed.

## V14 (12 December 2026 KST)
Exact static-field optimum and directed continuum recovery certificate for the fixed V13 reference model. Run from the archive root:

```
python code/static_spin_exact_v14.py
python code/transport_certificate_v14.py 8192 8
python code/reaction_requirements_v14.py
python code/design_review_v14.py
```

The code uses Python, SymPy for small exact determinants and integer polynomial arithmetic, and the standard-library Decimal/Fraction modules. `reportlab` is used only for the review figure. `results/static_spin_exact_v14.json` contains the actual integer coefficients; `results/transport_certificate_v14.json` contains outward enclosures and analytic errors. Coarse and failed-development records are retained. The unexecuted manual-only private workflow is not a dispatch or a confirmation of free compute. Physical synthesis, reaction-specific specialist computations and fabrication approval remain open.
