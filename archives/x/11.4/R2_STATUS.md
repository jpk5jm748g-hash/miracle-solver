# EP R2 — cumulative authority status
**Date:** 2026-11-30 KST. **Author designation:** Han Jae Jun, Chungnam National University. **Overall: NOT CLOSED.** No peer review, experimental fabrication, or literature-priority claim. R1 archive verified against all 18 supplied checksum entries; latest authority contains all R1 proof sections, numerical modules, plots and evidence; its former conclusion and historical closure ledger are superseded by cumulative R2. No older authority PDF duplicated.

## Exact theorems established in R2
- Sharp unconditional transfer frontier for all finite-dimensional passive generators with specified damping and centered operator-norm bound; explicit saturating controls and free-time optimum. Does not bound actual actuator energy.
- Sharp simultaneous two-ray tracking with shared survival and arbitrary finite matrix control: p* = exp(-2 alpha T)(2 gamma-r)/(2 gamma+r) for R1 circular EP loop; equality by Gram construction. Unequal survival and simultaneous actuator caps remain open.
- Exact fixed-number passive scattering QFI optimum N^2 spectral-width^2 and sharp 16 N^2 ||V||^2/alpha^2 class bound; explicit non-EP NOON saturator. Mean photon number alone admits unbounded QFI (rare high-number sectors); no unrestricted resource-free optimum.
- Stable active EP: exact observed-port QFI/N = 3600/97; noise occupation 48, power gain 49, explicit pump number balance 12+48 Phi. Finite-time unitary dilation spectral-width bound, with explicit variance bound for finite-second-moment unbounded generators. These are model results, not experimental performance.
- Exact 3D vector Maxwell critical-damping EP on invariant azimuthal E sector of PEC solid torus, analytic energy law, rational eigenvalue enclosure, and retuning bound for uniform material and geometric perturbations. Dimensionless eigenvalue in [5.813159990436, 5.817580494198]. Exact acoustic and quantum invariant-sector analogues. This is a separate conducting-cavity design, not a full 3D dielectric dual-ring solver or a proof of full-space simple multiplicity. No claim of two-control monodromy for this real critical-damping family.

## Numerical evidence
- Local Python/SciPy/SymPy Galerkin and algebra checks, rational Bessel root signs and Temple enclosure. `r2_results.json` and `r2_verify.log` record exact and floating evidence separately. 42-mode estimate 5.813583922834865; finite-basis matrix residual is not a rigorous PDE error. True eigenvalue is rigorously bounded by the rational analytic interval.
- GitHub public standard hosted runner: generic Bessel-root and critical oscillator tests only, both PASS; commit e813408c5ce8500fb600d448be1602a83f79fc4a; PR 50 unmerged; run 46362814194; job 141661591540; retrieved log excerpt included. Private `Dr` visibility/write permission checked; no private research uploaded to either repository. No new Deepnote execution claimed; R1 pending record is historical. No paid runner requested.

## Open obligations
- R1 dielectric dual-ring full-vector Maxwell extraction and control with real materials, dispersion, backscatter, ports, fabrication tolerances, and measured constitutive data; the new PEC cavity is a distinct exact model.
- Actual actuator energy and finite-rate constraints, unequal survival exact tracking, non-Markovian and gain-saturation device models, resource-matched active/all-state architecture optimum.
- Full hardware fabrication, quantum noise measurements, calibration and real device performance; unrestricted 100% efficiency is not established.
- Novelty/priority and formal proof-assistant certification have not been established. All proof hypotheses and model restrictions retained.

## Reproduce
Verify the archived bytes before regenerating: `sha256sum -c SHA256SUMS.txt`.
```
python analytic_mesh.py > analytic_mesh.json
python analytic_figures.py
python deepnote_solver.py > local_results.json
python check_convergence.py
OPENBLAS_NUM_THREADS=1 python r2_verify.py > r2_verify.log
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```
R1 numerical results are historical and may vary by library versions or eigenvector ordering. R2 static manuscript values are from archived evidence. For regenerated values, update corresponding tables and rerun checks; exact rational sign checks are deterministic. The archive includes one compiled A4 portrait authority PDF, all LaTeX sources and figures, internal scripts, local logs/results, GitHub standard solver workflow and actual retrieved excerpt, historical R1 status and new status. The independent workflow is accessible at https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46362814194 .
