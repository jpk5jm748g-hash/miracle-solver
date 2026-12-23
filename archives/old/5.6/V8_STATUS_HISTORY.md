# V8 — Cumulative local-proof ledger

Date: 2026-11-26 (KST)
Author: Han Jae Jun, Chungnam National University
Scope: theoretical and synthetic numerical work only; experimental measurement explicitly excluded.

The V7 archive was checked against every entry in its SHA-256 manifest before editing. Previous extension sources, inherited scripts, figures, data and historical ledgers are retained. The main source was updated with the V8 abstract/conclusion additions, current version and V8 extension input. No inherited theorem is deleted. Previous ledger entries 1–36 retain their explicitly limited domains and historical proof status. Their numerical verifiers were rerun; this is not a new line-by-line proof audit of every earlier statement.

## V8 local statements (37–44)

| ID | Statement | Status and exact domain |
|---|---|---|
| 37 | Nonzero invariant law under raw, unclipped detuning | CLOSED for finite lattice, uniform pump P > gamma_R Lambda/R, G positive; no uniqueness or per-site nonvanishing; for original normalized V3 parameters certified at J=16, not uniform in J |
| 38 | Scalar nonlinear comparison and no-slip basin bracket | CLOSED: 16-fold improvement of the guaranteed unforced initial radius; sharp static nonvanishing radius 1, dynamic no-slip radius bracket [1/12288000,1]; not exact dynamic optimum |
| 39 | Exact OU safety-envelope decay exponent | CLOSED for independent stationary OU and specified amplitude budget, Dirichlet eigenvalue with explicit bounds; survival comparison for certified field tube; not actual nonlinear phase-slip rate |
| 40 | Finite-time small-noise action | CLOSED for specified finite lattice, stationary OU initial law; LDP bounds and envelope exponent, conditional on a certified lattice no-slip comparison for winding upper bound; not long-time metastability |
| 41 | Constructive completed winding transition | CLOSED on finite lattice with independent site-resolved detuning and reference carrier initial state: explicit finite-action control, positive probability and LDP lower bound; not stationary slip intensity |
| 42 | Joint quantum–continuum limit | CLOSED for V7 high-occupation Lindblad lattice, smooth finite-horizon continuum solution, K(J) >= exp(J^2), bounded smooth local tests and fixed-order local moments; not fixed-density quantum UV limit or optimal K(J) |
| 43 | Phase diffusion and exact constant-tilt coefficient | CLOSED for V3 filtered model and simple long-wave branch; does not prove nonlinear phase reduction |
| 44 | Linear Gaussian thermodynamic coherence | CLOSED for mean-zero unwrapped EW phase sector; exact chi=1/2, z=2, beta=1/4; not nonlinear polariton KPZ universality |

## Numerical and exact checks (new)

- Rational inequalities: Lambda bound 2.2 < n_c=2.25 < n_e=16/7, density floor 8.214722855422104e-6 (total site-density, normalized units). Initial-radius improvement exactly 16. New radius 1/12288000.
- One seeded 16-site selected-channel sample-driven raw OU simulation: initial mass 0.001, minimum sampled mass 0.0006953641951255539, terminal 9.812321714788279, raw max abs detuning 9.8208809175, RK4 timestep refinement max difference 1.46579968e-5. OU samples linearly interpolated between sampling times; not a certified interval trajectory or stationary-law sampling.
- OU Dirichlet eigenvalue shooting root for b/sigma=1.5: 0.6693039996807002 (a=1), enclosed analytically between 0.5966227112 and 0.6701363796. At b/sigma=1 the exact positive eigenfunction 1-x^2 has eigenvalue 2a. Numerical root checks are not interval root enclosures. Other brackets and results in JSON.
- Constructed completed polygonal transition: relative winding 0 -> 1, conservative dimensionless duration 0.0006003840177965361, max vertex discrepancy 0.0027304185068072707 vs analytic bound 0.290120198447762. Control action upper bound 7.275130689e7 at unit OU rate and variance parameter; extremely conservative. This is a deterministic constructive path, not a Monte Carlo estimate of slip probability.
- Phase branch: nu=41/20, numerical ratio at k=1e-4 is 2.050000048976968; tilt=-11/50, finite difference -0.22000019228585188. EW Fourier sum max differences versus infinite-ring prediction at L=32,128,512: 0.16863115, 0.03918733, 0.00959766; continuum quadrature error 4.44e-16.
- Joint weak-limit bound is analytical via exact V7 Husimi identities, exponential occupation tail and extensive energy cutoff; no super-exponential K numerical time propagation was attempted. No experimental data used.
- English main PDF: 61 A4 pages, 26 figures, two pdflatex passes, no overfull or undefined-reference warnings in final log. New pages and title rendered and inspected.

## Inherited verifier rerun (isolated copy)
- verify_colored_t3_v5.py: PASS
- verify_continuum_v3.py: PASS
- verify_exact.py: PASS
- verify_extension.py: PASS
- verify_gaussian_v4.py: PASS
- verify_robust_micro_v6.py: PASS
- verify_t3_dephasing_v4.py: PASS
- verify_v7.py: PASS
- verify_v8.py: PASS

## Exact residual theoretical interfaces (OPEN; measurements excluded)

1. Nonlinear raw-noise stationary phase-slip rate: V8 gives a nonzero invariant law in a specified finite lattice regime, the exact scalar OU envelope rate, and a finite-action completed transition. It does not establish an actual killed nonlinear principal eigenvalue/quasistationary law, stationary slip rate, uniqueness of nonzero law or unrestricted continuum nonzero law. The density-floor pump criterion deteriorates under mesh refinement at fixed pump.
2. Exact maximal nonlinear stability basin: certified lower radius improved 16-fold, with geometric upper bound one for the no-slip basin, but no equality of lower and upper values. Static nonvanishing and scalar comparison optimality are not actual basin optimality.
3. Physical microscopic handoff: simultaneous high-occupation/mesh scaling is proved, but fixed physical density quantum continuum renormalization, optimal scaling, material-dependent exciton–photon–phonon/reservoir reduction and full transverse/upper-band estimates are not determined. A bath Hamiltonian/spectral density and physical geometry would be necessary to specify the stronger target; this is theoretical input, not just measurements.
4. Nonlinear stochastic thermodynamic criticality: exact diffusion/tilt and EW benchmark are established, but the original model has nonzero tilt and may have phase defects and nonadiabatic reservoir dynamics. A rigorous nonlinear phase-reduction and universality limit is not proved.

Overall: 44 cumulative local-model entries, 8 V8 additions CLOSED in the listed domains. The unrestricted theoretical objective remains OPEN even after excluding real measurements. No 100% global closure or physical-efficiency claim.
