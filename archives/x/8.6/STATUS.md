# R09 validation ledger — 2026-12-13 KST

**Overall physical device: NOT CLOSED.** R09 adds seven theorem/lemma environments (77 cumulative) to the complete prior R08 proof content. The nominal new dielectric scalar port is distinct from the R05–R08 metal torus. Do not transplant either model's efficiency to the other device.

## New model theorems — CLOSED in stated domains
- Exact weighted bright/alternating-spin reduction of a Lambda array with identical local losses; one passive orthogonal loss pseudomode; not a complete Er multilevel Hamiltonian.
- Finite-linewidth arbitrary-control extraction bound and sharp asymptotic optimal output coupling for fixed positive intrinsic and optical losses. 99% ideal cycle requires intrinsic cooperativity about 158401 or greater, before other losses.
- Finite polynomial inverse control with retained cavity and parasitic mode. Exact rational Bernstein subdivision certifies the absence of a singular spin amplitude, finite pulse strength and one-leg efficiency > 0.99739139.
- Exact passive delayed-loop model, quantitative trapezoidal kernel error and all-frequency prescribed-output comparison. With loop coupling disconnected at T, finite drain of 800 physical revolutions. Lumped delay cycle > 0.99284152.
- Symmetric 32-cell distributed loop gives cell delay D/32 and amplitude error < 3.194e-7. Requires identical local taps, direction-even combination and carrier phase. No Maxwell approximation is used within this scalar network theorem.
- Arbitrary external scalar return delay at reflection amplitude <= 1e-4, matched reciprocal write/read, 0.9999 external power per traversal, isolated spin loss and hold-only dephasing. Cycle > 0.99414187, average logical fidelity > 0.99787967. Extra bounded system Hamiltonian/Lindblad perturbations give population > 0.99204185. Fidelity number does not include the additional perturbation budget.

## Actual verification
- 96 input hashes passed. Exact Fraction certificates ran successfully; 4096 dyadic Bernstein subintervals for final pulse, rational sqrt lower/upper endpoints and exact Taylor drain bound. JSON files preserve exact fractions.
- Independent four-state Radau integration and separate scalar spin-square ODE: max amplitude discrepancy 9.085e-11; absolute energy-balance error 5.687e-13. Three delayed-reflection integrations (method of steps), 2001 real-frequency transfer-ratio diagnostics, and direct sampled prescribed-source loop convolution at conservative lumped delay. Full delayed self-consistent trajectory was not numerically solved; the rigorous comparison proof supplies the lower bound.
- New paper compiled, PDF layout reviewed and separate vector schematic generated. New source and logs retained. Initial typesetting table overfull warning fixed. No external GitHub/Deepnote solver run; simple internal numerical integration and exact arithmetic only.

## Physical obligations — OPEN
1. Actual material-specific multilevel Hamiltonian, complete branching matrix, site-resolved optical/spin frequencies, dephasing, thermal initialization and phase-coded Lambda drive; validate the orthogonal discarded pseudomode approximation. Literature parameters are not a jointly demonstrated 32-ion parameter set.
2. Full-vector Maxwell cross-section and ring/combiner solution: phase/group index, dispersion, field normalization, intrinsic Q ~1.74e7 with local coupling, 64 directional taps, fabrication and phase matching, reflection, coupling and switch/reset losses. The schematic is a network target, not a manufacturing mask. The exact delay theorem assumes local ideal broadband coupling and scalar splitters.
3. Microscopic Green tensor and quantitative comparison of the actual frequency-dependent bath (including R08 Drude spectrum, if used) to this model. No physical microscopic Markov reduction or absolute 100% claim.
4. Actual control bandwidth, transition isolation, noise bounds and hardware implementation; experimental validation. Hold time is 71 microseconds in the 142 microsecond optical-lifetime proxy, not the earlier R08 optical storage time.

## Design decisions
Changed the storage excitation from optical to auxiliary spin and introduced a separate strongly overcoupled dielectric distributed port. Used the Er:Si literature only to set a dimensional scale; no assumption that measured single-ion g, intrinsic Q, spin T1/T2, or branch selection are simultaneously achieved in this device. The prior R08 source is recoverable by reverse patch; only the cumulative PDF is superseded. The original R08 archive remains the authority for historical hashes.
