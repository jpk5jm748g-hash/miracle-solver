# EP R1 — status and reproducibility
Date: 2026-11-28 (KST). Author designation: Han Jae Jun, Chungnam National University. Overall research status: **NOT CLOSED**. The report is an archival model-level paper, not a peer-reviewed paper or a claim of literature priority.

## Evidence layers
- PROVED: doublet discriminant and Jordan structure; generic Puiseux splitting and codimension; winding and quantitative robustness; real Möbius label bundle versus complex eigenline; passive transitionless conditional permutation; projective speed and survival bounds; sharp passive coherent-state QFI theorem; exact matched EP/non-EP counterexample; ideal TEM network EP, continuum generator and finite-difference truncation bound.
- MODEL-CONDITIONAL: Markovian reservoir dynamics; Gaussian measurement likelihood; finite-mode acoustic/electromagnetic/quantum reduction; single-excitation vacuum-erasure interpretation. No universal active/nonclassical metrology or control optimality claim.
- NUMERICALLY CHECKED LOCALLY: sparse 1D Maxwell generator (16/32/64/128 cells per ring); 12 natural-loop trajectories; independent tighter DOP853 repeat. No interval-certified ODE result. `local_results.json` and `convergence.json` are internal numerical results, not external or experimental data.
- EXTERNAL DEEPNOTE: existing running Basic CPU project reused; new notebook and block created, live execution submitted. The final observed run status was running/snapshot pending; no result returned. `deepnote_status.json` records the IDs/status. No new machine or detached run requested.
- OPEN: vector 3D Maxwell extraction including transverse modes, ports and fabrication; calibrated materials/actuators; gain pump and full noise budget; unrestricted optimal-control frontier; all-resource quantum metrology; real hardware and measurements. All 15 research obligations are tracked in the manuscript.

## Reproduction
Python 3 with NumPy, SciPy and Matplotlib. Verify the archived bytes with `sha256sum -c SHA256SUMS.txt` before rerunning. From this directory:
```
python analytic_mesh.py > analytic_mesh.json
python analytic_figures.py
python deepnote_solver.py > local_results.json
python check_convergence.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
The external block uses exactly `deepnote_solver.py` (newline at EOF may differ). Eigenvector ordering and last-bit errors may differ across libraries; match by eigenvalue/target rather than by arbitrary column label. `results.tex` includes static tables corresponding to the archived numerical evidence; if rerunning, compare results and regenerate table values before updating the manuscript. `ring_design.pdf` is an ideal network diagram, not a foundry mask. `main.pdf` is the A4 portrait authority document. `SHA256SUMS.txt` hashes packaged files except itself. No historical artifacts are included because this is R1.
