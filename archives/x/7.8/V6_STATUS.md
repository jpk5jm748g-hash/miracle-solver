# NFTR V6 — verification status, 3 December 2026 KST

**Unrestricted atomistic-to-device goal: NOT CLOSED.**

## Actual advances
- V5 cumulative archive: all 76 payload hashes verified before editing; historical theory and data retained. Earlier proofs are not all independently re-proved in this revision.
- External professional solver: QE 7.6 OpenMPI pinned conda-forge build on a standard public GitHub runner; all 3 SCF and 3 Gamma DFPT computations completed. The actual solver artifact and workflow hashes match. Raw dielectric values 9.390684044, 7.541932678, 7.101550579 and raw TO frequencies 791.006508, 788.599556, 788.242428 cm^-1. The raw acoustic residuals and charge sums demonstrate incomplete convergence. No full electronic band structure, gap certification, surfaces, finite-temperature linewidth or full nonlocal response was computed in the successful run. Further refinement run submitted, still in progress at final evidence snapshot. No Deepnote.
- Exact microscopic one-mode response reconstruction, LST/determinant relation for specified optical subspace. 80 Ry rounded inputs give local QS model enclosure [1131223,1421092] W/m^2 (3,590,400 cells; omitted tail <=2.310e-5 W/m^2); damping stipulated 9e11 rad/s. This is a fixed-model integral enclosure, not real material uncertainty. Earlier V5 local retarded enclosure remains unchanged for original parameters.
- Exact interacting two-qubit collision model: energy-conserving controlled finite rotations, unique stationary populations, cycle current, energy/entropy identity and optimal contact-rate split. Rational example j/r=512/2542425, optimal split 1/2. No autonomous interacting reservoir proof or identification of physical SiC collision rates.
- Volume-independent finite-time bounded perturbation estimate: exact, but not uniform in time; common bounded current required for energy estimate. Not a proof of an interacting long-time NESS.
- Robust gap tolerance: exact root uniqueness and rational global optimization for V4 reduced local-pressure/local-flux class. Plate clearance contraction and positive second variation proved for ideal simply supported thin square tiles. Minimum rail width class global heat-benefit score bracket [-449956,-449953] W/m^2 at stipulated conductivity 1 W/(m K). Exact positive-score conductivity threshold 52061049/353192000 W/(m K); a 0.1 W/(m K) model gives +209.973 kW/m^2 at 12 nm nominal gap. No actual rail material with all assumed properties identified. Score is optical flux minus bypass, not net electric power.
- All arithmetic newly performed locally uses exact Python fractions for the rational checks and mpmath.iv/NumPy outward arithmetic for fixed-model integration. Assumptions of V4 numerical implementation retained. No proof-assistant certification, actual experiment, independent replication or peer-review claim.

## Remaining
1. Converge material-specific force constants and dielectric response independently in cutoff and k mesh; surface geometry, finite-q dispersion over full Brillouin zone, anharmonic damping, response uncertainty and quantitative atomistic-to-nonlocal-Maxwell validation. High-refinement solver run is not finished at evidence snapshot.
2. Continuous autonomous interacting electron-photon-phonon NESS with conserving dynamics and overlapping reservoirs beyond both harmonic and repeated-contact classes. Finite-time perturbation is insufficient for long-time closure.
3. Actual fixed-material three-dimensional device with coupled radiative/phonon/electron, pressure, support stress/buckling/thermal expansion, fabrication and actual auxiliary power constraints, certified global optimization. Full physical 100% energy/exergy recovery not established.
4. Independent replication and experiments.

## QA
One cumulative A4 manuscript, historical proof texts retained, new V6 proof text included in main body. Current source and PDF, old and new evidence, scripts, rational/interval results, logs, SHA-256 manifest and ZIP integrity. No research manuscript uploaded to public solver repository; only generic SiC benchmark workflows were modified. See github_solver/V6_EXECUTION.md.
