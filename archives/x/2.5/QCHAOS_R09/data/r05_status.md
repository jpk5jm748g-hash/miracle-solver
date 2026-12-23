# QCHAOS R05 — verification status
Date: 2 December 2026 KST
Overall: PARTIALLY CLOSED.

## Baseline
R04 archive sidecar verified; 64/64 internal manifest entries passed before changes. Earlier R01–R04 source sections, code, data, figures, and historical external solver records preserved. Main PDF, main TeX, README, STATUS and manifest superseded; R04 STATUS, manifest and archive hash archived in data/.

## Proven in R05 (stated domains only)
- 3D Poisson support process: corrected frontier drift E[R(t)] >= gamma*t - 1/6; exponential lower-tail bound for each speed < gamma; weighted-support upper cone for each speed > [2+1.6*cosh(1.6)]/1.6 gamma = approximately 3.8274645 gamma. The infimum can be numerically estimated, not an exact butterfly speed. No shape theorem claimed.
- Haar shell uniform off-diagonal concentration; gap-multiplicity equilibration bound (known pure-state specialization); exact full and connected SFF of finite-range dressed Gaussian fields. Not generic deterministic local ETH/RMT.
- Exponential l-bit coupling model: volume-uniform perturbation bound O(|epsilon| t [1+log(1+J0*t/hbar)]^d), with an exact integrated-minimum refinement no worse than R03's quadratic estimate; vanishing-error time window stated. Ballistic one-excitation leakage for uniform and staggered resonant fields. Staggered model has [H0,V] != 0 and at least one-half asymptotic leakage beyond the proved positive cell-velocity threshold. Not an instability theorem for strongly disordered phases.
- Finite-window thermal Schwarz–Pick estimate with both temporal boundaries and explicit factorization-error budget; uniform interior strict nonattainment for bounded spectral bandwidth and nonvanishing normalizer. No conventional local thermodynamic MSS saturation proof.
- Fixed finite circuit architecture and bounded ancilla resources: constructive arbitrary-unitary gate net gives a global additive-optimality bracket, with computable-input evaluation error accounted for; exponential enumeration, not a scalable compiler. Exact two-site non-Clifford recovery example. Equality-to-one decision for arbitrary computable real inputs not claimed.

## Executed local verification
`code/r05_verify.py`; stdout `data/r05_local_run.log`, raw results `data/r05_results.json`.
Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8.
- Exact integer generator: 4,095 configurations, 380,928 weighted transitions, scaled minima 30/36/60 (denominator 30); PASS. Infinite-lattice incident edges included. Finite configurations are a regression check, not the general proof.
- 48 direct-spectrum SFF cases, max difference 5.5512e-16; 12 ensemble settings with 16,000 samples each (shared samples across times); sample deviations within 1.28 sample standard errors, illustrative only.
- Fourier ring moments: 7 times; maximum absolute second/fourth moment discrepancy 1.39e-17 / 1.17e-10; staggered Bloch propagation 4 times, final t=3200 characteristic-function difference 1.113e-5 and sampled tail 0.692142. These are ordinary floating-point calculations, not interval certificates or proof of asymptotic convergence.
- Integrated lattice bound tested at 150 times; finite-window strip inequality at 37 points; 483,814 one-qubit grid candidates across six grids; last grid fidelity 0.9995287147 for one example whose exact optimum is one; grid error bound remains loose (pi/6). Two-site benchmark 17 angles, max residual 4.45e-16.
- Initial comparison assertion failed because the endpoint time bound can exceed the old integrated quadratic estimate at short times. Corrected by deriving the exact integrated minimum phi(x); rerun passed. The failed assertion was not a counterexample to either theorem; no evidence suppressed.

## External computation
No new professional external solver needed for elementary proofs, exact integer enumeration or local NumPy/SciPy calculations. No new GitHub or Deepnote execution; prior GitHub Actions run 46362628849 and R01 Deepnote records preserved. No public upload of research.

## Remaining general obligations
Deterministic local chaotic strong ETH/RMT (including energy-dependent off-diagonal ansatz); exact 3D shape and limiting speed; generic disordered noncommuting MBL stability; conventional physical MSS saturation with local interactions and controlled factorization; scalable/nonbounded resource decoder synthesis and hardware validation; independent verification and bibliographic priority. No proof-assistant certification or new experimental data.

## Build
53 A4 portrait pages. latexmk final build succeeded with no overfull boxes or unresolved references in final log. All pages rasterized and inspected in montages. One cumulative PDF; prior raw data and code preserved. Archive and manifest SHA-256 checked.
