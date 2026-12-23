# AQS R9 — current closure ledger
12 December 2026 KST. R1–R8 source content, original code and data retained. Earlier statuses are historical.

## CLOSED in the declared mathematical model
- Exact general fixed-setting optimum M_min(51,2)=209 for initial tangents with mixed product density preparation and binary product POVM. The R7 lower bound is matched by the first 209 rows of the R8 rational frame. Both arbitrary HP/TA two-local linear generator identification and necessity on local GKSL sums are covered.
- Every pair block has rank 209 and nullity 7. Every singleton block has rank 12. The 10047-by-8925 joint residual has rank 8925 in both F_127 and F_251. Nonzero pivot products are 20 and 193. Full rank over Q and R follows because 32750 is invertible in each field. Two computations use a shared reduction with different primes and remainder implementations; this is not a formal proof-assistant verification.
- Existence of a finite error amplification bound for 209 rows (cofactor/Hadamard bound); not a practical numerical conditioning certificate.
- Verified Neumann left-inverse bounds for the separate 216-setting design: 1275 pair and 51 singleton blocks; maximum certified residual 327409823/549755813888; pair inverse infinity norm upper bound 12133383 and singleton bound 23. Uses explicit IEEE binary64 rounding ledger and exact rational final bounds. These are upper bounds, not actual optimal inverse norms.
- Exact archived-frame ambiguity: unknown Pauli setting labels can be conjugated jointly with the generator by local Z operators while known computational-basis preparation and Z readout holdout remain invariant. Consequently physical transverse sign anchors cannot be bypassed with these data alone.

## Executed in R9
- Local Python 3.13.5 / NumPy 2.3.5 / C++17 OpenMP calculations; actual execution logs and matrix fingerprints in data/r9_*.
- 85 prior code/data/requirements files verified byte-for-byte against parent R8 manifest. Historical R8 README, STATUS and blueprint preserved separately. Prior external QuTiP and GitHub provenance and actual public aggregate data retained. No new raw measurements, device runs, external specialist-solver jobs or GitHub modifications.
- A4 English manuscript compiled twice, 65 pages; title and new/final pages rendered and inspected. No removal of earlier theorem sections; only latest cumulative PDF/TeX distributed to avoid duplicate manuscripts.
- Published PRX paper and Zenodo record 17750419 rechecked; the inspected public sources do not expose the full physical setting-ID codebook. No inference of that missing mapping or new labeled physical refit.

## OPEN / precise remaining obligations
- Exact pure Pauli fixed-setting minimum; tighter or experimentally useful left inverse for the 209-frame; arbitrary graph or k-local setting optima; globally optimal joint shot/control/time/runtime budgets and unrestricted time-dependent/non-Markovian identification.
- Actual archived physical setting labels; independent target/device calibration, leakage, readout, drift, timing, encoding and model remainder. No new laboratory data or independent device accuracy certification.
- Universal 100% accuracy or unrestricted problem resolution not established. R9 solves the exact setting-count problem in the specified model, not all quantum simulator certification problems.

Decisions: use first 209 existing rows and joint nullspace elimination; retain 216 mode and 495 pure Pauli baseline, use two primes, charge finite-time and physical calibration errors separately. No unverified claim of new experimental accuracy or originality priority.
