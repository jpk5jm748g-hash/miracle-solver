# NFTR V4 — verification status, 1 December 2026 KST
**Unrestricted atomistic-to-device goal: NOT CLOSED.**

## Proven / numerically certified in specified mathematical domains
- Prior archive V3 manifest: all 38 listed hashes verified before edits; old status and archive manifest preserved. This is integrity checking, not independent proof-assistant verification of every historical theorem.
- Literature-based local SiC electrostatic p-flux: analytic reflection bound and improper tail, interval quadrature over 57,446,400 rectangles gives [1285458.5489, 1362751.9719] W/m² at 10 nm (conservative rounded endpoints). Includes both tails, upper tail <2.458e-5 W/m². NOT a retarded or nonlocal certificate, no measured material uncertainty.
- Stable 3C-SiC-anchored cubic coarse optical model: exact passive susceptibility, lattice dispersion and resolvent error bounds at low momentum, explicit nonidentifiability of the surface from bulk parameters alone. Effective charge is fitted, not a DFT Born charge. Separate parameter set from local flux. Negative optical dispersion cannot be extrapolated to infinite momentum without stable completion.
- Exact independent-boson electron-phonon local transition spectrum at all local coupling orders; sideband probability tail |m|>12 <7.661e-10 for specified S=1 and T=400 K. NOT an energy-current or full interacting transport error.
- Joint continuous relaxed TPV voltage/filter optimization with log budget, recombination and fixed parasitics: global optimum 57148--57425 W/m², enclosure width <0.49% of lower bound. All optimum voltages within 0.15722--0.16836 V. Feasible filter at 0.162890625 V and efficiency 44.09--44.42%, budget verified. NOT a material-specific causal filter design.
- Reduced robust gap and support optimum with stipulated pressure law: derivative root bracket [20.11536918,20.11538918] nm, global by monotonic branch derivative. Other outputs approximate. Objective is useful optical heat minus bypass, not electrical power or total heat. Prescribed engineering inputs, no fabricated support properties claim.

## External solver and physical blockers
Private GitHub repository metadata access confirmed; public solver repository README retrieved. No external solver execution or Actions dispatch, no repo modification, no commit/run SHA, no fee or paid computation. Direct workflow dispatch was not exposed by available connector; free private-runner quota and pseudopotentials not verified. Bulk QE starter input files are supplied explicitly as NOT RUN. Real surface-specific electronic/ionic IFCs, Born charges, phonon damping, nonlocal surface and retarded continuum connection, steady interacting many-body transport with overlap, causal physical realization of spectral matching budget, and certified full 3D geometry/industrial parasitics remain OPEN. Actual device and independent replication/novelty not established.

## QA
Python scripts executed and JSON certificates/logs retained. Interval results assume correct mpmath.iv and IEEE-754 arithmetic; not formal proof assistant certificates. One cumulative A4 PDF, sources and SHA-256 manifest. Historical logs are retained for provenance. No experimental data.

All 39 pages rendered and visually reviewed at contact-sheet scale; no overfull boxes or undefined-reference warnings in the final TeX log.
