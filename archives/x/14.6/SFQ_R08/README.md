# Classical superconducting digital logic — R03 cumulative authority

Integrated `manuscript.pdf` and `manuscript.tex` retain R01/R02 and add R03 proofs. No obsolete manuscript is included. Read STATUS.md for distinct scopes. No measured chip data.

Local reproduction from SFQ_R03 (Python requirements.txt):

```
sha256sum -c SHA256SUMS.txt
python code/simulate.py
python code/verify_logic.py
python code/certify.py
python code/certify_driven.py
python code/shaped_check.py
python code/continuous_opt.py
python code/prefix_pipeline.py
python code/jtl_stochastic_mc.py
python code/jtl_pulse_search.py
python code/certify_r03.py
python code/certify_optimized_line.py
python code/r03_designs.py
latexmk -pdf -interaction=nonstopmode -halt-on-error manuscript.tex
```

Monte Carlo is numerical and not a continuous-SDE confidence interval. Re-running generates data and changes the distributed manifest; verify before execution. Interval certificates rely on mpmath.iv arithmetic.

## External solver via Drive / Colab
Open SFQ_R03_external_solver.ipynb in Colab, authorize Drive, and Run all. Expected input: `/content/drive/MyDrive/SFQ_R03_External_Solver/SFQ_FOUR_GEOMETRY_R03_20261127_SLIM_CUMULATIVE.zip`. The notebook verifies the manifest, installs ngspice and Icarus Verilog on the Colab runtime, runs five numerical SPICE regressions and two HDL testbenches, and copies logs and result manifest to a new `results_*` folder under the same Drive path. Drive itself does not execute the solver. No Colab execution or output was returned during R03.

Alternatively install ngspice/iverilog on an authorized local or cloud host and run `python code/run_external.py --out /path/to/results`. Read each record and its waveform/testbench result; process exit alone is not a pass. The sampled SPICE drive approximates the analytic source and no SPICE output constitutes a rigorous stochastic or quantum certificate. The new quantum bounds require physical Hamiltonian and bath extraction before use in the processor. No PDK provided.

## R04 (2026-11-27 KST): Deepnote and conditional closure
The authority manuscript is `manuscript.pdf` (42 A4 pages); complete LaTeX sources include `manuscript.tex`, `r04_extensions.tex`, `r04_deepnote_results.tex` and figures. Compile using `latexmk -pdf manuscript.tex`. All R01–R03 mathematical/data sources are retained except the superseded Colab notebook. R03 input archive and manifest were verified before updating; earlier execution logs are historical.

Reproduce new certificates from the project root: `python code/certify_r04.py`, `python code/certify_r04_interfaces.py`, `python code/opt_r04_series.py`. `code/generate_r04_decks.py` generates the new model circuit decks. `SFQ_R04_Deepnote_portable.ipynb` and the portable scripts are reproducibility aids, not the byte-identical executed notebook. The actual four successful live run outputs were collected from Deepnote and summarized in `data/r04_deepnote_results.json`; the exact executed notebook and full run snapshots were saved to the Deepnote project as `SFQ_R04_Deepnote_executed.ipynb` and `SFQ_R04_Deepnote_runs.json`. Project ID: 61a966fd-fdcb-49f5-8faf-4023f65e75e4. Notebook ID: 0223e54d28484fe6a8954084ad3ac102. External ngspice 44.2 and Icarus Verilog 12.0 executed in Deepnote live mode. Detached mode was quota-blocked. No other project was stopped. SPICE models were ideal deterministic behavioral models with default logged temperature 27 C; 4.2 K thermal noise is treated in separate SDE models. The optimized series root is interval-certified but its distinct generated deck was not separately simulated. No foundry PDK, hardware measurements, or full-device wall energy claim.

Integrity: `sha256sum -c SHA256SUMS.txt` from project root. The package hash is supplied separately. Overall physical-system target remains OPEN.

## R05 — current cumulative authority (2026-11-29 KST)
`manuscript.pdf` is the latest integrated manuscript. Compile with `latexmk -pdf -interaction=nonstopmode -halt-on-error manuscript.tex`. Includes all historical R01–R04 material and `r05_extensions.tex`; no older authority PDF included. Verify manifest before reproducing. New commands:
```
g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off code/r05_guarded.cpp -o /tmp/r05_guarded
/tmp/r05_guarded 8192 > data/r05_guarded_local.json
python code/certify_r05.py
# Optional floating-point regression (actual Deepnote output already included):
python code/r05_reference.py
```
Deepnote reused R04 project and notebook in live mode. Successful external Python result is archived in `data/r05_deepnote_reference.json`; guarded C++ external compile timed out, local guarded run completed. Source is the same C++ file written in Deepnote. The Python script reconstructs the executed block algorithm; local logs are distinct from external output. The confidence statement requires ideal iid words and stated arithmetic, and fixed-seed PRNG output is not a deterministic probability proof. All new claims are restricted to named models; actual low-BER loaded repeated SFQ and physically calibrated global optimum remain OPEN. Public process descriptors and cooler ratings are cited in the manuscript. No actual PDK or hardware data.

## R06 (1 December 2026 KST)
The integrated manuscript adds the exact Gaussian likelihood transfer, robust initial perturbations, binary discrimination, original-line strict-energy idle reset, an alternative one-trigger passive 3JJ direct capture theorem, optimized restricted scaling and nominal energy, saturated quantum pointer and reliability-aware replication stress test. Run `python code/certify_r06.py` and `python code/certify_r06_oneport.py` to regenerate the R06 JSON certificates. `code/search_r06_oneport.py` is the exploratory seeded design search, not part of the proof. It is not necessary to rerun the exploratory search to verify the selected exact-decimal design. The new SPICE deck/checker and manual private GitHub runner handoff are supplied but not externally executed in this revision. Previous R04 external results are historical. See STATUS for the exact interface gaps. No fabricated device or measurement is claimed.

## R07 (3 December 2026 KST)
R07 adds a stopped surviving-ensemble recurrence, exact inverse-diagonal tube widths, a matched passive RC output load, ideal net-flux decoding with a declared conditional noise tail, finite linear quantum bath partition equivalence, a finite-time pointer bound, and continuous reliability-constrained scaling. Run the new verification commands from the package root:

```sh
python code/draw_r07.py
python code/certify_r07.py
python code/certify_r07_component.py
python code/opt_r07.py
python code/r07_loaded_regression.py
python code/r07_quantum_interface.py
```

Use `mpmath` 1.3.0 (interval arithmetic), Python 3.13.5, SciPy 1.17.0 and NumPy; exact current threshold and all interval arithmetic are model-level checks, not a proof assistant certification. The R07 nominal finite-edge SPICE deck is `code/jtl_r07_loaded.cir`; the separate `code/verify_r07_spice.py` expects an actual ngspice output file. GitHub standard-runner configuration under `github_solver/.github/workflows/sfq-r07-spice.yml` installs ngspice if absent. To use it, place the workflow at the root `.github/workflows/` of an authorized private repository with the `code/` directory, verify free runner quota, and dispatch manually. It was not uploaded or run this revision; no external solver result is claimed. All new Python computations were internal, and the historical Deepnote results remain historical only. The integrated article contains every new theorem in its main body, not a separate supplement.

## R08 — latest cumulative authority (2026-12-13 KST)
The authoritative English A4 manuscript is `manuscript.pdf`, compiled from `manuscript.tex` and its extension files, including `r08_extensions.tex`. R07 canonical archive and manifest were verified. The archive retains all historical source/data/figure/extension files. No prior ZIP is nested. Superseded authority PDF replaced by integrated PDF. New exact ideal circuit and detector are in `figures/receiver_meter_r08.pdf`; this is a lumped blueprint, not GDS, PDK or fabrication-ready layout.

From the extracted project directory:
```
sha256sum -c SHA256SUMS.txt
python code/certify_r08_receiver.py
python code/certify_r08_meter_system.py
python code/r08_receiver_regression.py
python code/draw_r08.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```
The exploratory `code/search_r08_receiver.py` and its output are not a proof of global shape optimality. It was run before interval certification. The main interval verifier may be slow; it relies on mpmath.iv. R08 data and logs are prefixed r08 or stored in data/r08_logs. `r08_nominal_trace.csv` contains the full sampled dimensional ODE trace (repeated cycle-boundary timestamps are intentional). SPICE file `code/jtl_r08_receiver.cir` uses finite ramps for a separate numerical regression. Its new external run was not performed. The private GitHub manual solver recipe is `github_solver/R08_RUN.md` and `github_solver/.github/workflows/sfq-r08-spice.yml`. No repository mutation, dispatch, paid compute, or Deepnote in R08. Actual physical-system status remains OPEN; see STATUS.md.
