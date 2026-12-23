# R21 proof and execution audit — 2026-12-03 KST

## Parent integrity
- Parent R20 slim ZIP SHA-256: `899c6e322a07a0a9dcae0142a0220e431999a2a98c5a9790c92e26144070133e`.
- ZIP CRC and all 266 listed internal SHA-256 entries verified in this run.
- Parent archive's authority PDF hash: `05d48bf8478ee010cf3898add08c7cb6b3d9a09f8ddf5ef971db6133ee6f72ec`.
- Separately delivered R20 PDF hash: `501d235a2057961d3d2e7bc3f96e46b5b9e9d9826f9bb675d992dd06e4a88083`.
- All 154 pages had identical extracted text and 0.45x PyMuPDF RGB raster bytes; use the manifest-verified archive copy as the parent. Do not infer byte identity or proof validity from rendering identity.
- Historical proofs and imported algorithms were **not** fully independently re-proved in R21. New proof is self-contained and does not require the earlier external FPRAS.

## New local proof ledger
| Claim | Justification / local conditions | Status |
|---|---|---|
| Cut proxy B <= 24 beta t N/ell | Count cut planes including seams, two spin species, two hop directions | CLOSED |
| Z(s) >= Z0 | Block charge rotations; trial state in the same global canonical sector | CLOSED |
| Poisson path mean = exact propagator | Ordered Duhamel expansion, sorted Poisson event times, true complex CAR coefficients | CLOSED |
| Half-amplitude HS second moment | Schatten Hölder with inverse exponents summing to 1/2; exact block reference; no U in B | CLOSED |
| Positive joint occupation boundary law | Hilbert–Schmidt square after integrating amplitudes; not original HS sign elimination | CLOSED |
| Batch approximation TV and relative Z | Hilbert-space variance, Cauchy–Schwarz, normalization, Markov/median amplification | CLOSED |
| Block-factorized pinned evaluation | Full Jordan–Wigner block parity strings; canonical count coefficient convolution; both boundary projectors | CLOSED |
| Subexponential runtime | h = O(exp(B)/eps²), pair contraction cost h² exp(O(ell³)); Poisson cap, rational precision and conditional normalization audit | CLOSED at stated bound |
| Arbitrary block-symmetric M | Even/odd half-product factors, exact Poisson expansion for each T factor, positive Jensen lower bound Z_M >= Z0 | CLOSED for this split, not original kinetic-interaction HS split |
| R18 joint positive Kubo law | Two independent interval paths, two inserted hop labels, trace Hölder, clipped unbiased average, rejection bound | CLOSED at subexponential approximate-sampling cost; no pointwise relative oracle claim |
| General polynomial-time counting and efficient pointwise relative weights | exp(O(N^(3/4))) remains superpolynomial; cannot label as FPRAS | OPEN |
| Original doped HS positivity and mixing | Signed/complex integrands are not probability densities; replacement boundary law is different | OPEN/not established |

## Actual verification
- `code/verify_r21.py`, `results/verify_r21.json`, and stdout are from actual local Python/NumPy/SciPy execution. Seed 20261203. The program uses floating point and independent finite-sector CAR assembly, not interval arithmetic or formal proof checking.
- Four-site ring: (p,q)=(2,1), beta=0.85, U=(8,7,9,6), B=0.748; direct exact-diagonalization trace 473.77939168773173. 100 independent batches per h=8,32,128, total 16,800 half-amplitude paths. The average conditional occupation TV decreases from 0.0145220 to 0.00219637. This is not a measured asymptotic scaling.
- 45 joint pinned weights, 4,000 conditional samples from one shared batch, and 5,000 independent Kubo estimators at one point (each estimator uses two paths). The full Kubo rejection algorithm is established analytically, not executed end-to-end at scale in this code.
- Eight-site simple periodic cube: (3,2), U=8, beta=0.72, 1568-dimensional sector, all three axes hop. Nonzero boundary-path self-pair trace 56271.50663956303; relative contraction error 1.2930092063801062e-16. Direct/reference comparison error 4.44e-15.
- Six block-symmetric Trotter factorizations (odd/even M); exact arithmetic proof separate from numerical checks.
- Numerical cut couplings are modest to keep small-instance MC tractable. No claim that an arbitrary strong-cut benchmark or large-scale runtime was measured.
- Bit-complexity proof includes numerical strengths as parameters; actual code is a floating-point reference implementation rather than certified arbitrary-precision production sampler. Continuous TV claims refer to the ideal continuous model or bin-index pushforward; a finite-bit sample is not in TV close to a continuous density without jitter.

## Execution policy and scope
- No new GitHub run or specialist solver was required: ordinary Python/NumPy/SciPy suffices for these tests. No Deepnote. Historical GitHub run records remain in the archive. No new external publication or upload.
- No device or circuit needed for this mathematical algorithm; the computational block architecture is diagrammed in the English proof.
- Sources: Troyer–Wiese 2005, DOI 10.1103/PhysRevLett.94.170201; Mann–Helmuth 2021, DOI 10.1063/5.0013689 (high-temperature context only). No universal novelty/priority assertion.
- Final bottleneck: remove the superpolynomial cut/block tradeoff without changing arbitrary fixed nonzero doping and both extensive populations. The worst-case general sign-problem hardness result does not independently settle this specific Hubbard model.
