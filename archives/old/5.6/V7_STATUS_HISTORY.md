# V7 — Cumulative local-proof ledger

**Date:** 2026-11-25 (KST)  
**Author:** Han Jae Jun, Chungnam National University

V6 archive checked against its entire SHA-256 manifest before modification. V1–V6 statements, figures, code, data and prior status history retained; earlier ledger numbers 1–31 retain their previous scope. V7 adds five proved statements in `V7_SPATIAL_LIMIT_EXTENSION.tex`. Re-execution of inherited code is a reproducibility check, not a new proof of every inherited theorem.

## V7 local results

| Ledger | Statement | Status |
|---|---|---|
| 32 | Explicit all-mode Wiener-algebra nonlinear radius | CLOSED, specified V3 normalized model; exact rational matrix certificate; sufficient radius, not the sharp basin |
| 33 | Interacting spatial quantum-to-complex-field weak error O(1/K) | CLOSED, fixed lattice with specified lower-polariton/reservoir Lindblad jumps, coherent preparation and compact smooth tests; uniform polynomial-moment convergence on finite horizons |
| 34 | Sequential quantum–lattice–continuum handoff | CLOSED, first K→∞, then mesh h→0 for a smooth continuum solution; no joint limit or quantum ultraviolet theorem |
| 35 | Nonlinear stationary winding-preserving law | CLOSED, bounded tanh-transformed colored Gaussian control with explicit forcing budget; not unrestricted Gaussian noise |
| 36 | Calibrated optical coherence reconstruction | CLOSED, passive Markov vacuum observation with known full-column-rank transfer; no sample data |

## Numerical and exact checks

- V7 `verify_v7.py` PASS: rational Machin pi bracket, 13 rational Lyapunov matrices verified by exact Sylvester determinants and exact residual margins, all-high-mode analytic estimate, zero-mode rational projectors. C=64, alpha=0.04, nonlinear K=120, B=14; r=1/768000; initial chart budget 5.086263020833333e-9, continuous forcing budget 1.4532180059523809e-11. Optimal sufficient forcing supremum 5.812872023809524e-11. These are conservative sufficient bounds in a specified normalized Wiener norm, not necessary or physical tolerances.
- Nine interior two-mode Husimi-adjoint polynomial checks against direct quantum matrices: maximum discrepancy 8.32847949227958e-17. This checks the local generator identity; the proof of the finite-horizon weak limit is analytical, not a finite-K time-propagation simulation.
- Covariant mesh endpoint RMS differences at 32, 64, 128 sites vs 256-site spectral numerical reference: 0.5980023740, 0.1594279917, 0.04042979068. Observed reduction ratios 3.75 and 3.94. The reference is not an interval-certified continuum solution.
- Synthetic calibrated coherence reconstruction operator-norm error 1.0080078269970331e-15. Not measured detector accuracy.
- Source and PDF retain previous 20 figures and add 3; A4, 52 pages. PDF compiled twice; new pages rendered and inspected, no overfull boxes or undefined references detected in final log.

## Exact remaining interfaces (OPEN)

1. Original unbounded OU spatial noise: finite-lattice Feller invariant-measure existence and killed nonlinear Markov generator / survival law identity proved, but not uniqueness of a nonzero-condensate invariant distribution, exact first-passage rate, or continuum unbounded-noise metastability. The bounded Gaussian-driven controller is a different applied noise distribution; its infinite no-slip lifetime cannot be attributed to raw Gaussian noise. A first exit is not necessarily a completed slip to a different winding.
2. Sharp nonlinear stability basin: the explicit positive sufficient radius is certified, but the actual optimum over all perturbations is not computed. Optimization of the sufficient quadratic budget is not optimization of the true basin.
3. Physical semiconductor handoff: actual exciton–photon–bath scattering coefficients, upper-band projection size, transverse confinement, exchange seam, momentum-filter implementation, pump and detector transfer data are not supplied. Joint quantum/continuum scaling and a fixed-density continuum quantum-field renormalization are not established. All model constants remain illustrative.
4. Original physical experiment and device-level efficiency: no measured device data or absolute efficiency claims. Thermodynamic-limit universal critical exponents and unrestricted stochastic vortex lifetime are not proved.

**Overall:** 36 cumulative local-model ledger entries, five new V7 statements CLOSED in their specified domains. The unrestricted physical research objective remains OPEN. No general 100% physical-efficiency or universal-resolution claim.

## Inherited reproducibility rerun (V7)
verify_exact.py PASS
verify_extension.py PASS
verify_continuum_v3.py PASS
verify_gaussian_v4.py PASS
verify_t3_dephasing_v4.py PASS
verify_colored_t3_v5.py PASS
verify_robust_micro_v6.py PASS
