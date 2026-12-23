# BIOPHOTON R08 — slim cumulative research package

Single cumulative English manuscript, Han Jae Jun (Chungnam National University), 1 December 2026 KST. 50 A4 portrait pages; retains R01–R07 and original Figure 1 on page 4. R07 Section 14 contains the new guarded random-flight certificate, time-dependent layer inverse, fixed-field optimal mode measurement, and finite-channel obstruction. All data synthetic; no device or specimen measurements.

## Reproduction
From this directory run `sha256sum -c SHA256SUMS`. Install Python dependencies from requirements.txt. Replay the R07 exact certificate using `OPENBLAS_NUM_THREADS=1 python verify_r07.py` and `python verify_r07_aux.py`. These read the distributed independent validation counts in `r07_samples.npz` and retain the earlier R04 proposal arrays. The exact certificate records uncertainty intervals, weights, parity bases and rational residuals; the numerical pseudoinverse and similarity-vector proposals are checked by exact arithmetic. To rerun the 36 million guarded paths, use a separate copy and run `OPENBLAS_NUM_THREADS=1 python verify_r07_paths.py` (default 2,000,000 per batch, PCG64 seed 2026120107). The sample generator overwrites the new sample NPZ batch by batch; use only a completed run. IEEE binary64 arithmetic, correctly rounded square roots and ideal IID uniform-word assumptions are explicit in the paper. Pseudorandom reproducibility does not establish IID. No specialist external solver was used.

Historical verification files and data remain available: `verify.py`, `verify_r02.py`, `verify_r04.py`, `verify_r05.py`, `verify_r06.py` with their corresponding archived inputs, results and logs. Run in order on a separate copy if regenerating older arrays. R06 replay uses `r06_samples.npz`; delete that file only in a copy if regenerating R06 trajectories. Compile only the cumulative `manuscript.tex` with `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice. `STATUS.md` distinguishes proved statements, finite-confidence results, open theoretical problems and empirical gates. `SHA256SUMS` covers the delivered snapshot, not files regenerated after editing.

## R08 extension (1 December 2026 KST)
The authoritative cumulative manuscript is now 50 A4 portrait pages. Original Figure 1 remains on page 4. Section 15 adds deterministic continuous-transport enclosures, absorption-coded stationary inverse, passive mode-budget optimum, and exact joint optical-information optima. Earlier R07 files and results remain archived with their original scopes. Run `OPENBLAS_NUM_THREADS=1 python verify_r08.py` and `python verify_r08_aux.py` from a copy to reproduce the new exact checks. Results are `r08_deterministic.npz` (integer numerator arrays, denominator `den`; shape (3,48,80); point and uniform-voxel intervals), `results_r08.json`, `results_r08_aux.json`, `verification_r08.log` and `auxiliary_r08.log`. Input integrity and the separate R07 certificate replay are in `input_R07_integrity.log` and `replay_r07.log`. The deterministic grid is deliberately coarse: all eight full residual tests are inconclusive, and the R07 statistical result is not relabeled deterministic. The absorption modulation and receiver models are distinct new specified mathematical acquisition/optimization classes. No external specialist solver was needed or run. Use the final SHA256SUMS to verify the delivered snapshot before regenerating files.

## R09 extension (2 December 2026 KST)
Authoritative manuscript: 56 A4 portrait pages. Original Figure 1 remains on page 4; Section 16 starts on page 48. All previous R01–R08 code/data are retained, except the authoritative manuscript and cumulative status/readme/manifest updated in place. `input_R08_integrity.log` records the 57 input hash checks. Reproduce new calculations in a copy:

```sh
OPENBLAS_NUM_THREADS=1 python verify_r09.py
python verify_r09_simplex.py
python verify_r09_optics.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The transport outputs are `r09_n2.npz`, `r09_n3.npz`, `r09_intersection.npz`, `results_r09_transport.json`, and the simplex/optics result JSONs with matching verification logs. Integer probabilities use denominator 10^9. `r09_intersection.npz` contains point and uniform-voxel lower vectors, three bands by 48 sources by 81 categories (80 ports + loss). The original rank proof remains incomplete deterministically; the new ideal direction-tagged rank is a different observable. Optical mode examples use exact rational arithmetic, not a real device Maxwell simulation. No external solver or physical experiment was run in R09. `SHA256SUMS` authenticates this delivered snapshot before reproduction.

## R10 extension (3 December 2026 KST)
Authoritative manuscript: 62 A4 portrait pages, single cumulative main text, original Figure 1 page 4, R10 section 17 begins page 55. R09 input manifest verification is preserved in `input_R09_integrity.log`. Reproduce the new exact integer/rational checks from a copy:

```sh
sha256sum -c SHA256SUMS
python verify_r10.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

`results_r10.json`, `verification_r10.log` and `r10_interval_counterexample.npz` contain the new numerical certificates. The NPZ stores integer per-band probability vectors with denominator 10^9, including the loss category. It is a witness within the archived probability enclosure, not a transport realization. `design_R10.md` records the design extension. See the latest section of STATUS.md for exact theorem domains and unsolved interfaces. Prior source/code/data preserved; no separate supplement, no new image generation, no external solver or specimen/device measurement. All newly reported results are mathematical or synthetic.

## R11 (2026-12-12 KST)
Cumulative update to the R10 source and PDF. The previous sections and evidence are retained; the title-page date, running revision and summary/conclusion are updated and the R11 section is inserted before the conclusion. Reproduce the new finite arithmetic certificates with `python verify_r11.py` (Python, NumPy, standard-library Fraction). This generates `results_r11.json` and `r11_contrasts.npz`; `verification_r11.log` records the executed checks. `r11_port_map.csv` is the exact 80-port electronic processing map; `design_R11.md` describes the implementation and missing physical interfaces. Rebuild with `pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex` twice. `input_R10_integrity.log` records verification of all 78 incoming manifest entries. No new ray sampling or specialized external solver was needed for the analytic results. All reference calculations are synthetic; no experimental verification or complete original-scope resolution is asserted. See STATUS.md for the original full-rank, full directional inverse and physical Maxwell-design boundaries.

## R12 (2026-12-13 KST)
Authoritative cumulative 74-page A4 manuscript; R12 section begins page 67; original Figure 1 remains page 4. Reproduce the new checks in a copy of this archive:

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python verify_r12.py
python verify_r12_aux.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The original stationary rank lower bound is 8, not 48. Separate synchronized path-gated response has exact rank 48. `results_r12.json`, `results_r12_aux.json`, `verification_r12.log`, `auxiliary_r12.log`, `failure_r12.log`, `r12_contrasts.npz`, `r12_port_map.csv`, `r12_timegate_map.csv`, and `design_R12.md` contain the new certificates and reference acquisition/design definitions. No external solver or physical experiment was run. The earlier data and proofs are preserved; the manuscript, README, STATUS and checksum manifest are updated in place. All synthetic examples are labelled. See STATUS for remaining scope.

## R13 (2026-12-14 KST)
Authoritative cumulative 80-page A4 manuscript; Section 20 starts page 72; original Figure 1 remains page 4, new clearance diagram Figure 9 is on page 77. All earlier numerical arrays, figures, scripts, proofs and logs are retained. The original stationary deterministic rank lower bound is now 10 (not 48); the R07 statistical and R12 synchronized full-rank results remain in their distinct scopes. The affine outgoing inverse uses full directional data and a regularity assumption, not the integrated camera outputs. The finite-NA single-layer Maxwell result is a certified minimax value enclosure in a fixed ideal material family, not whole-collector efficiency.

Reproduce the executed R13 checks in a copy:

```sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python verify_r13_rank.py
python verify_r13_inverse.py
python verify_r13_optics.py
python draw_envelope_R13.py
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

The integer outputs and their original stdout logs are `results_r13_{rank,inverse,optics}.json` and `verification_r13_{rank,inverse,optics}.log`. `r13_contrasts.npz` and `r13_port_map.csv` contain the ten correlated electronic contrasts; `design_R13.md`, `collector_envelope_R13.scad`, and `figures/clearance_R13.pdf` give the new geometric clearance design. The CAD source is an envelope model, not an assembled lens prescription. `failure_r13.log` and the exploratory scripts preserve the unsuccessful coarse quadrature and its refinement. The new analytic inverse uses published attenuated pair transform results; the exact arithmetic script checks only algebra and norm/clearance constants, not a full numerical RTE reconstruction. The planar Maxwell subproblem was analytically reduced and checked by directed integer intervals; no FDTD/FEM or specialist external solver, GitHub job, or measurement was performed. Input and preservation records are supplied. No claim of 100% original-scope resolution.
