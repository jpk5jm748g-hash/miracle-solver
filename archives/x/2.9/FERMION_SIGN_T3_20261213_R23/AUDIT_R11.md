# R11 cumulative audit — 25 November 2026 (KST)

## Scope and reproducibility
- Baseline R10 archive SHA-256: `1ea8e1c542c1a64a72b9a4d6f2d27e3205689cdabed74e40179e9c57c5c7c43e`. All files in its internal checksum list verified before edits.
- `results/R10_theorem_inventory.csv` exhaustively lists all 74 theorem/lemma/proposition/corollary declarations in the original source and extensions, with source locations. This is a complete inventory, **not** 74 independent re-proofs or formal proof certificates.
- `results/r11_regression_batch1.json` and `results/r11_regression_batch2.json` record 26 prior core scripts actually run (all exit 0). Logs are under `results/r11_regression/`. Long historical empirical QMC runs and plotting scripts were not rerun. Previously retained numeric data are labeled historical. Finite-size numerical success does not certify a universal theorem.
- `code/verify_r11.py` independently tests six new interfaces; only the four-site rational determinant witness is exact arithmetic. All other numerical comparisons are double-precision corroboration. Neither the old nor new Python code is an interval-certified general bit-complexity solver.

## Local proof interface review
| Prior family (see inventory for declarations) | Interface rechecked or explicitly delimited |
|---|---|
| Gaussian HS, finite-dimensional Trotter, Grassmann/CAR trace, Wilson gauge pairing, antiunitary pairing | Local four-occupation Gaussian identity; constant centering; trace determinant; gauge commutation; even multiplicity; finite-volume operator-norm/Trotter separation. Pairing is sufficient only for specified representations. |
| One- and two-slice DPP covariance, Langevin, canonical projections | Positive principal-minor/Cauchy--Binet expansion; fixed-rank negative association; row-sum bound; cross-slice Cauchy--Schwarz. Bounds apply to specified M=1,2, curvature margin; not extrapolated to M>=3. Continuous-TV versus digital output distinct. |
| Fixed particle sectors, open/closed worldlines, seam cancellation | Exterior-power trace and cycle coefficient criterion at fixed step; ring seam parity; bridge recursion; Gaussian conditional means; binomial state-space size; no claim fixed density gives polynomial sector dimension. |
| Fixed rings, connected hopping cluster theorem and R10 | Schatten product bound, graded trace factorization, parity odd-word filter, exact Euler return counts, KP tail, fixed-margin truncation, connected-support inclusion-exclusion. New block proof explicitly changes finite-M splitting, preserves original H in limit. |
| Transverse density-interacting rings | Conditional ratio oscillation, symmetric influence upper bound, path coupling, telescoping annealing, finite-width state dimension, operator-log Trotter bound. No transverse single-particle hopping in this theorem. |
| Commuting global charge interactions | Simultaneous occupation decomposition, positive coefficient DP, Gaussian conditional recovery. Not equivalent to local Hubbard scattering. |
| One-hole/one-particle local 3D construction | Particle-hole constant shift, bipartite/seam compensator, two-carrier state dimension, conditional means. Extensive total occupation does not imply extensive mobile carrier count. |
| Repulsive pairing, Poisson--Duhamel, SOC/Kramers | Particle-hole spin transpose, diagonal constant, local parity operator norm, trace Holder, relative-variance/counting separation. Symmetry-breaking M=1,2 theorem does not extend by taking M to infinity. |
| Canonical repulsive duality, Gram positivity, spin--charge square identity | Full canonical Gram entries positive after integration; no pointwise off-diagonal Gram assertion; strict finite-M versus non-strict exact-Gibbs limits. New R11 integrates one collective mode and averages time reversal, with exact quantitative doping window. |
| Static down species and Dobrushin/FPRAS | Positive static-sector free trace, Matsubara derivative and resolvent expansion, torus shell count, column-sum contraction, pinning and probability floor. Mixing belongs to static occupation variables rather than full two-mobile HS law. |

## Exact failures of unrestricted interfaces
1. **Counting:** R10's KP summability proof uses rho<1 and fixed margin. R11 replaces the bound by weak interblock coupling, not a universal arbitrary-hopping proof. Local block dimension grows exponentially with block size. The replica method needs L=O(log N) for polynomial sample cost.
2. **Ungrouped doped HS positivity:** Eq. (R11 rational witness) gives a strictly negative product for allowed real Gaussian fields in a doped repulsive C4 Hubbard ring, and strict negativity extends continuously to a fully mobile 4^3 torus. This invalidates the requested positivity of that **specific** representation without regrouping. It is not a proof that all representations fail. The exact positive residual-field representation and impurity theorem are separate positive constructions.
3. **Strong extensive all-M mixing:** a nonnegative target is a prerequisite; a signed weight is not a probability law. The replica result is initialized mixing, not worst-case all Gaussian starts. Its bound is exponential in L for extensive strong interactions. The envelope theorem is worst-case and independent of M and local coupling U, but uses full Fock matrix evaluations in general and has a potentially exponential minorization cost. Neither proves worst-case polynomial volume cost for unrestricted strong-coupling 3D Hubbard.

## New closed domains
- All-slice and exact-Gibbs counting for strong fixed-size blocks and weak interfaces, independent of internal hopping/U in the convergence condition.
- Grouped nonnegative HS weight for both mobile species with |mu| <= 1/(2 sum_x U_x^{-1}); arbitrary flux consistent with bipartiteness. The window shrinks as 1/N for fixed uniform U. It is **not** the original full Gaussian law.
- All-doping all-M positive original Gaussian HS law for orthogonal local impurity cyclic subspaces, in particular one local interaction site in arbitrary Hermitian hopping (both species fully mobile).
- Replica second moment and all-M counting at L=O(log N); initialized polynomial HS mixing on positive-law families at the same bound, including fixed strong single-impurity coupling. The full general finite-bit continuous sampler is not claimed.
- Uniform-in-M, interaction-strength-independent worst-case HS envelope mixing; polynomial-volume cost on independent small blocks with logarithmically bounded kinetic spectral width. General full-Fock cost exponential.

The unrestricted three-way closure is not established. No historical theorem has been promoted beyond its hypotheses. No NP-hardness claim is made for every Hubbard parameter choice.
