# Quantum PCP GTSM R47 — exact proof ledger

**Date:** 2026-11-10 (KST)  
**Author:** Han Jae Jun (Chungnam National University)  
**Authority:** `QPCP_GTSM_R47_CUMULATIVE_20261110.tex`, `R46_ADDITION.tex`, `R47_ADDITION.tex`, and compiled A4 PDF (223 pages).  
**New text:** Section 44, printed PDF pp. 149–152. The original R10 authority PDF is included separately and appended as exactly 70 pages to the cumulative PDF.  
**Global status:** The R47 assertions below are CLOSED in their explicit scopes; general QMA-hard fixed-locality constant-relative-gap Quantum PCP is **NOT CLOSED**.

## R47.1 — construct an exact Clifford groundspace circuit from local incidence matrices: CLOSED

Input: any finite connected cell complex over F2 with explicit matrices `∂1 ∈ F2^(v×e)` and `∂2 ∈ F2^(e×f)`, satisfying `∂1∂2=0`; require at least one independent check. Place qubits on one-cells. Define `A_v` as products of `X` on incident edges and `B_f` as products of `Z` on each face boundary, and `H=Σ(I−A_v)/2+Σ(I−B_f)/2`.

- The CSS checks commute **exactly** from `∂1∂2=0`, have rational entries, are positive projectors and are constant-local when incidences are bounded.
- Let `r=rank_F2∂1+rank_F2∂2`, `s=e−r=b1(K;F2)`. Then `dim ker H=2^s` and `H≥I−P`, where `P` projects onto the common `+1` stabilizer eigenspace. The integer spectrum and the lower gap bound follow from a simultaneous stabilizer eigenbasis, not from a numerical fit.
- A polynomial-time symplectic Gaussian reduction constructs the Clifford unitary `W` with `P=W(|0^r><0^r|⊗I_(2^s))W†`. Sign correction is deterministic; no eigenvector information is supplied externally.
- The unchanged R46 compiler now gives `N=q², q=2^ceil(log2(32r)), M=(257/256)N²` two-local positive checks plus `s` spectators. Both R46 QG-3 and QG-4 operator margins `1403/131584` and `17/2056` hold without a supplied `W` or `B` for this source class.

**Scope:** commuting Pauli stabilizer input, not arbitrary QMA-hard local Hamiltonians. The Clifford encoder can have polynomial **circuit** depth and long-range gates. R46 output terms are two-local but include arbitrary-distance ordered pairs, not geometric nearest-neighbor couplings.

## R47.2 — topology (all-size statements): CLOSED

- `T³`: mod-two `b1=3`, groundspace dimension 8; on an L³ periodic cubic lattice `e=3L³`, independent check rank `3L³−3`.
- `Solid Torus S¹×D²`: mod-two `b1=1`, groundspace dimension 2. For a square-cross-section cellulation with `L` circle cells `v=4L`, `e=8L`, independent check rank `8L−1`.
- `Möbius reflection mapping torus (T²×[0,1])/(x,y,1)~(−x,y,0)`: the nonorientable 3-manifold is Klein bottle × S¹, with mod-two `b1=3`, groundspace dimension 8. Its nonorientability does not modify `∂1∂2=0` over F2.

Independent bit-exact enumeration of the **complete** finite incidence matrices for each `L=2,3,4` verified `∂1∂2=0`, both ranks, every source term's locality (≤6), and a nonempty face incidence for each edge: **9/9 examples passed**. These finite examples corroborate, but do not prove, the all-size homology formula.

## R47.3 — blockwise Gaussian certificate with approximate reference sector: CLOSED

Given *a computationally specified* `P=W P0 W†`, `Q=I−P`, and `H≥0`, assume the block inequalities

`||PHP||≤a`, `||QHP||≤v`, `QHQ≥B Q` for `B>0`.

Set `F(H)=I−exp[−(ln16)H²/B²]` and `F0=Q(I−exp[−(ln16)(QHQ)²/B²])Q`, extended by zero on `P`. Then

`||F(H)−F0|| ≤ η := (ln16)(a/B)² + 2 sqrt(ln16/π) (v/B)`.

Proof: `Hbd=PHP+QHQ` has `||H−Hbd||=||QHP||`, and Fourier–Duhamel Gaussian Lipschitz control applies to arbitrary Hermitian matrices. The `P` block contributes at most `(ln16)(a/B)²`; the `Q` block has exact `15/16` Gaussian energy lower bound. The R46 filter-level proof applies to `F0`. As `D*` is positive unital, both QG residuals decrease by at most `η/2`.

Under `a/B≤1/64` and `v/B≤1/256`, use `ln16<3` and `ln16<π` to get `η<35/4096`, hence exact strict rational margins:

- `R3=K/M−3I/32−D*(F(H))/2 ≥ (13453/2105344) I`.
- `R4=5I/32+F(H)/2−V†(K/M)V ≥ (8413/2105344) I`.

This does **not** assume the reference sector is invariant under the actual source. The full-space operator norm of the high-energy `QHQ` block is unrestricted. The general block inequalities may themselves be difficult to certify from an arbitrary succinct source Hamiltonian; no polynomial-time test is claimed for that general setting.

## R47.4 — explicitly noncommuting, frustrated toric source outside R46 perturbation radius: CLOSED

For an L³ toric CSS code (any L≥2), let `P` be its algorithmically extracted groundspace projector, fix an edge `e`, and set `Hε=H0+(1/128)(I+X_e)/2`.

- All source terms are positive, rational and at most six-local; `Hε` is noncommuting and has strictly positive ground energy.
- A single-edge `X_e` anticommutes with an adjacent Z-plaquette: `PX_eP=0`, `QX_eP=X_eP`. Consequently `||PHεP||=1/256`, `||QHεP||=1/256`, `QHεQ≥Q`.
- The new R47 margins above apply uniformly in L.
- The perturbation norm `||Hε−H0||=1/128`, strictly **larger** than the previous R46 total-norm ball `B/256=1/256`, so this is an actual extension of that certified range.

A separate exact 2×2 noncommuting PSD example in `verify_r47.py` cross-checks the new block inequalities even with `QHQ=3I`, far above the normalized reference band.

## Endpoint / exact quantifiers

The restricted block hypothesis always implies an easy low-energy trial state: every normalized `ψ∈ran P` satisfies `<ψ,Hψ>≤a`. The stated class therefore cannot simply be labeled QMA-hard YES/NO local Hamiltonian instances, because it excludes source NO instances with ground energy ≥B when `a<B`. General QMA-hard normalized constant-gap approximation is **NOT CLOSED**. No theorem in R47 assumes its own conclusion or extends the stabilizer property to arbitrary noncommuting local terms.

## Build and checks

- Prior cumulative source includes 647 unchanged `\label` identifiers; independent R46 addition contains 24; R47 adds 21 distinct labels; no label collisions.
- `verify_r47.py`: exact GF(2) incidence and commutator enumeration for 9 topological complexes, exact rational derivation of R46 and R47 lower constants, and exact PSD/noncommuting one-qubit sanity case.
- Run `python verify_r47.py` to regenerate `R47_FINITE_CHECKS.json`.
- Compile via `pdflatex` **twice**, because the cumulative table of contents affects pagination. The PDF is 223 pages, including the last 70 unabridged historical R10 pages. The original historical R10 input file's bytes are preserved inside the ZIP (SHA-256 tracked).
- R47 addition pages 149–152 rendered and visually inspected; no new overflow detected. There are two pre-existing very small TeX overfull paragraphs in the historical main text (2.8 pt and 2.2 pt), not in the new R47 section.
