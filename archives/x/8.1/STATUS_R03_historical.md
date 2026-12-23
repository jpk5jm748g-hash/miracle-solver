# QPIC R03 — cumulative closure ledger (2026-11-29 KST)
Overall seven-host physical theorem: NOT CLOSED. R01/R02 analytical text, historical scripts and results retained in the current manuscript and archive. No separate supplement.

## New closed mathematical statements (only stated models)
- Finite-clock extraction: exponential hazard and cubic short-time bounds; strict finite-clock limitation within the undriven, single-excitation irreversible port model.
- Stationary excited-thermal diagonal independent-boson model: exact entire-photon purity and spectral-mass cutoff bound, Gaussian and single-discrete-mode positive series with Poisson remainder, strict purity loss for positive-frequency bath weight. Flat Markov population hazard and Condon coupling; no general cavity-dressed bath conclusion.
- Exact-rational TE/TM guided-mode brackets in lossless open symmetric SiN/silica planar slab with published decimal Sellmeier fits, at seven discrete wavelengths. Width 1e-12, no continuous-band or fabrication-uncertainty assertion.
- Beneš graph routing for any permutation: 128 ports, 13 stages and 832 switches per tile. Exact binomial comparison certifies 107 candidates per tile for union-bound 99% design target at assumed independent 99% sites within each tile. Functional yield lower bound 99.8646425%, not actual production yield. Independent pure-loss example exposes routing throughput constraint.
- Steady 1D uniform-flux slab heat solution, conditional on boundary conditions and homogeneous conductivity; not calibrated package thermal analysis.

## Executed Jupyter verification
- JupyterLab 4.5.3 installed; four notebooks executed via local Python Jupyter kernel with nbclient. No interactive GUI session or external Deepnote use claimed for R03. All saved notebook code equals corresponding Python source exactly; four final executions successful.
- 350 cavity finite-clock examples: zero observed violations, maximum excitation-count ledger error 1.4432899320127035e-15.
- 12 Gaussian examples and nine discrete phonon examples. Gaussian series/quadrature maximum difference 2.220446049250313e-16; largest analytic Poisson-tail numerical value 1.3223382155870074e-17. Tail bound is mathematical; floating point rounding not enclosed.
- Seven TE/TM pairs enclosed by rational arithmetic. Seven outgoing 2D annular resonance candidates using frozen real refractive indices; numerical singular-value residuals only, no complex root interval proof. Not full 3D vector torus.
- 200 128-port permutations checked for conflicts, exact graph identities and exact binomial threshold.
- Eight extended XYZ structures for seven families, including both 4H-SiC stacking sites. Unrelaxed nominal candidates only; no ab initio electronic calculation. GaN candidate does not model the cubic inclusion emission mechanism. Geometry checks only, charge and spin unresolved.

## Physical obligations remaining
1. Relax and converge actual seven-host candidate atomic structures; pseudopotential, functional and spin/charge choices; excited states, dipoles, phonons, off-diagonal couplings and nonradiative capture. No DFT/GW/BSE calculation executed: suitable engine and validated inputs not available. Public hBN linked computational payload not retrieved. Nominal seed coordinates are not actual sample coordinates.
2. Calibrated bath and injection statistics, optical/electrical driving, multilevel cavity memory, complete physical joint Pareto frontier. Analytical purity and rate bounds require specific hypotheses.
3. Finite-height full-vector open dispersive three-dimensional ring/waveguide/converter, bus coupling, actual field normalization, coupling rates, PDK and tolerances. Slab and open 2D annulus are reference models, not physical QPIC certification.
4. Real defect maps, covariance, spatial placement, thermal boundary conductances, injection and control cost. Exact binomial certificate is conditional on the specified site law; assumed loss and thermal numbers are examples.
5. Mask-level geometry, crossings/crosstalk, full quantum channels and application-specific resources. Beneš theorem gives abstract switch port compatibility, not physical low-loss route layout.

No universal physical simultaneous 100% finite-resource result or novelty priority is asserted. Material-independent numerical maxima require a specified admissible resource set.

## Document/package verification
- 28 A4 portrait pages; final pdflatex build twice, no overfull boxes or undefined reference warnings. All pages rendered and contact sheets visually inspected. Last page contains remaining references.
- Notebook outputs and SHA-256 source hashes recorded in jupyter_results_r03.json; R02 historical external runs separately archived. SHA256SUMS covers all delivered files except itself; external archive digest supplied separately.
