# V11 — cumulative scoped-proof ledger

Date: 2026-11-29 (KST)
Author: Han Jae Jun, Chungnam National University
Scope: theory and synthetic checks only; no measurements; one cumulative English article.

## Provenance
The original V10 ZIP is retained unchanged outside this release. All 82 entries of its manifest matched on extraction. The 58 inherited local statements, historical ledgers, source extensions, figures, and numerical files are retained. This is not a new full audit of all 58 proofs or a rerun of every old script. The previous ledger is `V10_STATUS_HISTORY.md`. Only the main source/PDF, README and current manifest/ledger are revised; the V11 section, verifier, output and one figure are added. No external solver was invoked.

## Six new scoped results (59–64; Section 25)

| ID | Result | Local status and limitations |
|---|---|---|
| 59 | Improved all-mode no-slip radius | CLOSED in unchanged V3/V7 chart; 14 rational matrices re-certified at alpha=9/50, C=67/5, K=25; radius 9/224450. Exact sharp radius OPEN. |
| 60 | Global nonvacuum finite-ring rank and crossing completeness | CLOSED with connected spanning qualifying edges, independent nondegenerate OU coordinates, positive reservoir and stationary nonvacuum law. Vertex zeros, tangencies and simultaneous cuts absent almost surely on compact time intervals. Exact total flux representation in extended nonnegative values. Finiteness/value of expected intensity, uniqueness and continuum version OPEN. |
| 61 | Strict positive necessary raw-noise pump shift | CLOSED for independent stationary OU and nonconstant smooth spatial profiles, finite H1 second moments of invariant laws. Explicit necessary lower bound. Above-gap existence, exact threshold and uniqueness OPEN. |
| 62 | Finite family of spatially localized depleted quantum counters | CLOSED in prescribed interacting contact/open fixed-ring model. Joint cutoff/contact limit, stationary nonzero occupation and count balances. Not a material bath derivation or a proof of macroscopic condensation. |
| 63 | Frequency-resolved conversion constraint | Exact secular algebra and counterexample CLOSED; conditional on finite-system Davies weak-coupling hypotheses, the one-frequency one-way bath gives the stated jump. Material-dependent rates and uniform microscopic limit OPEN. |
| 64 | Stopped nonlinear finite-mode stochastic phase convergence | CLOSED for fixed polar Galerkin dimension, specified phase forcing, bounded stopped region and finite slow time. RMS O(epsilon); not a full complex-field Galerkin limit or a dynamic critical exponent. |

## Reproducible checks
- `verify_v11.py` executed successfully; exact leading-principal-minor checks for all 14 old rational metrics at the stronger shift, exact Machin interval, high/zero/transverse bounds, joint polynomial budget, symbolic edge commutators and modulation coefficient cancellation.
- Exact 20-dimensional localized conversion identity and count commutators; exact three-level secular counterexample; exact 2-by-2 fast Lyapunov matrix. These algebra checks do not constitute a material bath simulation.
- Necessary noisy-threshold gap illustration: cosine profile, standard deviation 0.1, damping 1, excess gain range up to 1. Floating evaluation of the analytical bound: 8.398093104675338e-8. Not a certified numerical value of the true threshold.
- Deterministic finite-polar regression, 3 positive slow modes and conjugates, 64 collocation points, slow ring length 2pi, slow time 0.5. RMS errors: 0.0148172074, 0.00603928087, 0.00290796630, 0.00144283091 at epsilon 0.2,0.1,0.05,0.025. No sampled stochastic trajectories, no full PDE simulation, no claim of physical carrier compatibility at these arbitrary scale factors. The theorem is analytical and stopped.
- Output `results/v11_verification.json`; one new figure `figures/v11_nonlinear_phase.pdf`.
- 87 A4 pages; new section compiled twice; rendered new pages, checked text bounds and absence of undefined-reference/overfull warnings. One inherited amsmath warning is not a new issue.

## Remaining theoretical interfaces (excluding all measurements)
1. General continuum nonvacuum invariant law above the actual noisy threshold and uniqueness. Finite-ring stationary intensity numerical value and finiteness; continuum crossing law and quasistationary exponent.
2. Exact sharp no-slip attraction radius: 9/224450 <= r_ns <= 1. Not an equality.
3. Material-specific semiconductor exciton–photon–phonon local bath and transverse-band projection, uniform microscopic weak-coupling/cutoff limit and above-threshold macroscopic condensation. V11 only constructs a specified family of localized finite counters, with a conditional finite-system microscopic compatibility result.
4. Full nonlinear stochastic continuum phase reduction without finite-mode/stop restriction, large-time thermodynamic exponents and phase defects. V11 gives stopped finite-dimensional nonlinear convergence, not KPZ universality of the original model.

Overall: 64 cumulative scoped entries, including six V11 statements and 58 inherited historical entries. The unrestricted goal remains OPEN; a conditional implication or an exact representation does not mean its hypotheses or unknown density are solved.
