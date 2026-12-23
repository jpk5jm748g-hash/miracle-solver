# QSI-28: exact local verification ledger

**Domain:** original finite-volume spin-1/2 pyrochlore XXZ Hamiltonian with arbitrary complex Hermitian transverse exchanges and real onsite longitudinal fields. Finite lattice, standard Hilbert-space trace. No gauge-photon assumption.

## 1. Exact local six-neighbor norm

Let `B_i = sum_{j~i} J_ij S_j^-`, where `i` has exactly six neighbors. The complete commutator `[H,S_i^z]` is a 2-by-2 block anti-Hermitian operator with offdiagonal blocks `B_i` and `-B_i^dagger`. Its operator norm is `||B_i||`. In each fixed number-of-up-spins sector of the six leaves, every entry of `B_i` has modulus at most `Jstar`. Entrywise domination by the unweighted nonnegative lowering matrix, followed by the operator norm inequality on source and target Euclidean norms, yields `||B_i||<=Jstar ||sum_{r=1}^6 S_r^-||`. The spin-3 representation attains the maximum Clebsch–Gordan squared coefficient `3*4=12`. The *exact-integer* Gram characteristic polynomials in `data/star_R28_exact.json` show all lower sectors have maximum <=12. Thus `||[H,S_i^z]||^2<=12Jstar^2`. Equality in a stationary state: six uniform nonzero exchanges only, no Ising/field terms, ground-state energy `-sqrt(12)Jstar` and `[H,S_i^z]^dagger[H,S_i^z]=H^2`.

## 2. Local frequency domain

For stationary `rho=sum_b p_b |b><b|`, define the positive Lehmann measure `S_{rho,O}(B)=sum_{a,b}p_b 1_B(E_a-E_b)|<a|O|b>|^2`. Then `mu_2(rho,i)=Tr rho [H,S_i^z]^dagger[H,S_i^z]<=12Jstar^2` and total mass `mu_0=1/4`. Markov gives `W_i(|E|>=Omega)<=min(1/4,12Jstar^2/Omega^2)`. The older QSI-27 factorial-moment envelope supplies an additional certified term above `Omega>=2B_T`; it is used only in its valid range.

## 3. Exact Parseval for any unitary basis

For a complex unitary `U` on site indices and `O_u=sum_i U_{u,i} S_i^z`, set `z_i=<a|S_i^z|b>`. For each energy transition, `sum_u|sum_i U_{ui} z_i|^2=sum_i|z_i|^2`. All spectral weights multiplying this equality are nonnegative. Summation proves `(1/Ns)sum_u S_{rho,O_u}(B)=(1/Ns)sum_i S_{rho,i}(B)`. For untwisted `T^3`, apply the unitary Fourier transform on the primitive-cell indices separately for each sublattice to obtain the four Fourier Parseval sum rules. No translation symmetry of `rho` is used.

## 4. Tetrahedral frame and transverse neutron intensity

For tetrahedral axes `n_alpha`, the 3-by-4 axis matrix N obeys `N N^T=(4/3)I_3` and hence `||N||_op^2=4/3`. Intra-cell Bloch phases form a diagonal unitary matrix; the transverse polarization matrix is an orthogonal projector of norm at most one. Each transition amplitude obeys `||P_perp N D(q) x||^2<=4||x||^2/3`. Summing weighted transitions gives the pointwise *frame bound* `I_perp(q,B)<=4 mu^2/3 sum_alpha S_{q,alpha}(B)`. Averaging over q and using four local spectral tails gives `mean_q I_perp(q,|E|>=Omega)<=16 mu^2 T28(Omega)/3`. A finite Markov counting inequality gives the fraction of momenta with intensity >=eta. A pointwise **uniform** bound on I_perp itself is not derived.

## 5. Interfaces

- Gaussian: theorems are realization-wise with `Jstar` and `hstar` finite; no invalid replacement by variance under unbounded Gaussian disorder.
- T^3: exact orthonormal discrete Fourier phases; the 4-sublattice neutron frame is explicitly normalized.
- Z_2 / Möbius: arbitrary prescribed **unitary** modal transformations satisfy Parseval, but the physical twisted connection and ordinary momentum labels are not assumed.
- Solid torus: an orthonormal loop-mode basis also satisfies the same trace identity; the theorem alone does not identify a holonomy or magnetic monopole.
- Original spin Hamiltonian / gauge comparison / experiments: separated without simulation handoff assertions.

**Local proof status:** all four operator-algebra steps above are closed for the explicitly specified finite model; see `STATUS.md` for exact testing and nonclaims.
