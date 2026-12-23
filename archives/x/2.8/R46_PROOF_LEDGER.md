# Quantum PCP GTSM — R46 exact local proof ledger

**Date:** 2026-11-08 (KST)  
**Author:** Han Jae Jun (Chungnam National University)  
**Authority:** `QPCP_GTSM_R46_CUMULATIVE_20261108.tex` with `R46_ADDITION.tex` and compiled A4 PDF, 218 pages.  
**New text:** §43, PDF pp. 144–147.  
**Status:** R46 theorems CLOSED under the explicit premises below; **general QMA-hard fixed-locality constant-relative-gap Quantum PCP NOT CLOSED**.

## Exact input class (not assumed for arbitrary QMA instances)

Let the logical space be `(C^2)^(m+s)` and let `P0=|0^m><0^m|⊗I_(2^s)`. Input includes a rational positive constant `B >= 1/poly(m+s)` and a polynomial-size *provided* unitary `W`, together with a positive constant-locality input Hamiltonian `H` satisfying exactly

- `H W P0 W†=0`;
- `H >= B (I-W P0 W†)`.

The input includes an efficiently known exact ground projector. Such an input is not an arbitrary QMA-hard YES/NO Local Hamiltonian instance. Define the Gaussian filter `F=I−exp[−(ln16)H²/B²]`. The spectral theorem gives `0<=F<=I-WP0W†`, `F>= (15/16)(I-WP0W†)`.

## R46.1 — explicit polynomial, two-local, all-state QG-3 and QG-4: CLOSED

Use the exact finite-field linear code from R45, with `q=2^ceil(log2(32m))`, `N=q²`, `N=O(m²)` and nonzero codeword fractions `t∈[31/64,1/2]`. Attach `s` spectator physical qubits. The encoder `V=(V_C⊗I_s)W†`; the decoder `D=Ad_W ◦ (D_C⊗id_s)` is CPTP and satisfies `D(V ρ V†)=ρ` for all quantum input states.

For every ordered encoded-site pair `(u,v)`, list the positive contraction

`g_uv = (1/8)I + (21/32)[I−(I−Z_u)(I−Z_v)]`.

For each physical encoded site `u`, list `N/256` copies of `h_u=(I−X_u)/2`. All `g_uv` have norm <=25/32 and support <=2; all `h_u` have norm<=1 and support 1. Total number of positive terms:

`M=N²+(N²/256)=(257/256)N²=O(m⁴)`.

The direct operator proof, valid for all physical states (not just code vectors), gives

`K/M − (3/32)I − (1/2)D*(F) >= (1403/131584)I`.

Encoded completeness, valid for all logical pure or mixed states, gives the *strict* margin

`(5/32)I + (1/2)F − V†(K/M)V >= (17/2056)I`.

The unperturbed diagonal OR average has code excited-sector energies between `79531/131072` and `79/128`, code ground energy `1/8` and all other physical basis sectors >=`1/8`. The minimal all-space unweighted Gaussian residual is `1707/131072`; after the transverse checks the full-space lower margin is `1403/131584`. Encoded upper slacks are exactly `245/8224` on the ground and at least `17/2056` on the complement. The proof works for arbitrary, potentially highly non-diagonal `F` on the excited logical subspace because it uses operator-order bounds, not simultaneous diagonalization.

The terms are genuinely noncommuting: `[g_uu,h_u] ≠ 0`. There is nonzero coherent encoded–off-code coupling `⟨0^N|K/M|s_1⟩=−1/(514√N)` with normalized `|s_1>=N^(−1/2)∑_u|e_u>` (tensor any spectator factor).

## R46.2 — Gaussian noncommutative perturbation: CLOSED

For any Hermitian source perturbation `E` with `||E|| <= B/256` and `H'=H+E`, use the same `B`, local check list, encoder and decoder, and let `F'=I−exp[−(ln16)H'²/B²]`. The R44 Duhamel–Fourier Gaussian Lipschitz estimate proves `||F'−F|| <1/128`. Both exact margins remain positive:

`K/M − (3/32)I − (1/2)D*(F') >= (889/131584)I`;

`(5/32)I + (1/2)F' − V†(K/M)V >= (287/65792)I`.

No commutator smallness assumption, no preservation of the original ground state, and no product-state restriction are used. If `E` is a sum of positive constant-locality checks then the perturbed source is a standard positive local Hamiltonian.

Explicit interacting family: `H_m^(0)=∑_i |1><1|_i + ∑_(i<m) |1><1|_i⊗|+><+|_(i+1)`. It has an exactly known one-dimensional zero-energy space and gap at least one; the local terms do not all commute. `E_m=(1/(256m))∑_i |+><+|_i` is positive, norm at most `1/256`; `H_m^(0)+E_m` is genuinely frustrated, with strictly positive ground energy. An explicit Bell-preparing Clifford acting on sites 1–2 creates a known entangled ground vector and retains the source locality <=3.

## R46.3 — centered Gaussian with strong, extensive frustration: CLOSED

For a positive local source whose exact energy `E_*` and known groundspace `W P0 W†` are supplied and for which `H_*−E_*I >= B(I−WP0W†)`, the centered Gaussian `F_*=I−exp[−(ln16)(H_*−E_*I)²/B²]` satisfies the same original R46.1 margins without any small-coupling condition.

**Exact Bell-cell example.** Let `P_X=(I−X⊗X)/2`, `P_Z=(I−Z⊗Z)/2`, `|χ>=(|Φ->+|Ψ->)/√2`, and

`B_cell=P_X+P_Z+|χ><χ|+(1/4)|Φ+><Φ+|`.

All four summands are two-local positive contractions; `[P_Z,|χ><χ|] ≠ 0`. The cell has exact eigenvalues `{1/4, 1, 2−1/√2, 2+1/√2}` and entangled ground `|Φ+>`. A tensor sum of `t` disjoint cells has exact ground `|Φ+>^⊗t`, extensive energy `t/4`, and exact gap `3/4`, with a polynomial-size / constant-depth Bell-preparation circuit. Its centered Gaussian satisfies both all-state QG residual bounds for every `t`.

## Four geometry interface

- **Gaussian:** entire spectral filter and noncommutative Duhamel Lipschitz theorem.
- **T³:** physical register placement on a periodic lattice; **no nearest-neighbor implementation of the ordered-pair checks is asserted**.
- **Möbius:** permutation of physical sites and transport of the encoder/decoder, which preserves operator spectra and positivity exactly.
- **Solid torus:** explicit tubular cell placement; no unsupported topological mass gap or soundness is assumed.

The quantum energy inequalities follow from exact finite-field code weights and positivity, not from geometric terminology.

## Precise unresolved quantifier

The new compiler requires an *efficiently supplied exact ground projector* (and an excitation bound), so all base instances in its input class have an explicitly known zero-energy witness; the perturbative and centered examples are also efficiently recognized special families. There is still no uniform deterministic polynomial-time construction of fixed-locality positive output checks that satisfies normalized constant NO soundness and encoded YES completeness for *every arbitrary QMA-hard input* whose low-energy space is not given. Such a compiler is the still-undischarged QG-2/3/4 interface of R43. General Quantum PCP is **NOT CLOSED**. The paper neither takes this interface as a proven theorem nor declares a resolution of the conjecture.

## Independent checks and document integrity

- `verify_r46.py` verifies rational fractions exactly with `fractions.Fraction`, polynomial-code weights over GF(32), GF(64), GF(128) (4 input sizes), including direct trace enumeration for sizes 1–3; exact count includes all nonzero words for each size.
- Eight independent logical matrix spectral cases on noncommuting / frustrated source families passed; these are *not* full physical-matrix diagonalizations.
- Three tensor-sum Bell-cell eigenvalue/gap checks passed; two full logical centered-Gaussian Bell-source checks passed.
- 70/70 historical R10 PDF pages raster-identical to R45 at 72 DPI (SHA-256 of rendered pixels).
- 647 existing R45 LaTeX labels preserved; 24 R46 labels added; no duplicates.
- All 218 PDF pages are A4 portrait; new text appears on pp. 144–147.
- The source code is included; exact rational matrix examples support, but do not replace, the infinite-family operator proofs.

**Overall:** R46 derived QG-3/QG-4 on new precisely specified infinite source classes = **CLOSED**; universal QMA-hard fixed-locality constant-relative-gap Quantum PCP = **NOT CLOSED**.
