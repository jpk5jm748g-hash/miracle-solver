# QSI-28 FINAL STATUS — 24 November 2026 (KST)

Author: Han Jae Jun; Chungnam National University.

## CLOSED — exact original-microscopic-model assertions

1. **Optimal six-leaf star local second energy moment.** For the spin-1/2 pyrochlore XXZ Hamiltonian with Hermitian complex nearest-neighbor exchanges $J_b$ and arbitrary longitudinal Ising bonds/fields, every finite $L>=2$, site $i$ and stationary state $[rho,H]=0$ obeys $mu_2^{rho,i} <= kappa_i^2 <= 12 Jstar^2$, where $kappa_i=||sum_{j~i}J_{ij}S_j^-||$ and $Jstar=max_b |J_b|$. Six-leaf Gram sector maximum **exactly 12**, verified by integer characteristic polynomials. A seven-spin star ground state with $Jzz=h=0$ saturates $12Jstar^2$. Only this local second-moment constant is claimed optimal; the combined neutron-envelope coefficient is NOT claimed optimal.
2. **Improved all-temperature local high-energy tail.** For every $Omega>0$, the positive local two-sided Lehmann weight of $|E|>=Omega$ is bounded by the minimum of $1/4$, $12 Jstar^2/Omega^2$ and, when $B_T>0$ and $Omega>=2B_T$, the existing QSI-27 all-order upper bound $36Jstar^2/B_T^2 *4^(-floor(Omega/(2B_T)))$, with $B_T=12(|Jzz|/4+Jstar)+hstar$.
3. **Unitary mode Parseval identity.** For every fixed finite Hermitian Hamiltonian, stationary state and unitary transform on the site indices, the average mode spectral measure equals the average single-site spectral measure for every Borel energy window. This includes specified unitary twisted/seam mode bases, but does not define an unsupplied physical twisted crystal momentum.
4. **$T^3$ Fourier Parseval per sublattice.** On the standard four-sublattice periodic pyrochlore, (1/Nc) sum_q S_{q,alpha}(B)=(1/Nc) sum_c S_{c,alpha}(B) for each alpha, every spectral window, every stationary state and every fixed disorder realization, regardless of translation invariance of H or rho.
5. **Ideal equal-moment neutron frame.** With four tetrahedral local axes and equal magnetic moment mu, their 3x4 frame norm squared is exactly 4/3, and $I_perp(q;B)<=(4mu^2/3)sum_alpha S_{q,alpha}(B)$, including arbitrary finite-volume Gibbs temperatures and ground-state mixtures.
6. **Brillouin average and momentum-quantile bound.** For $B={|E|>=Omega}$, (1/Nc)sum_q I_perp(q;B)<=(16mu^2/3)T28(Omega)<=(64mu^2 Jstar^2)/Omega^2$, for Omega>0. For eta>0, fraction of momenta with I_perp(q;B)>=eta is at most min(1,16mu^2*T28/(3eta)). These are finite-volume all-temperature bounds with explicit normalization, not claims of a limit or a uniform bound for each momentum.

## TEST RESULTS — this execution, all 13 passed

- `tests.py`: **PASS**
- `audit_microscopic.py`: **PASS**
- `certify_local_R19.py`: **PASS**
- `certify_global_R20.py`: **PASS**
- `certify_star_R21.py`: **PASS**
- `certify_winding_R22.py`: **PASS**
- `certify_ward_R23.py`: **PASS**
- `certify_infiniteT_R24.py`: **PASS**
- `certify_fourth_R25.py`: **PASS**
- `certify_allmoments_R26.py`: **PASS**
- `certify_thermal_local_R27.py`: **PASS**
- `certify_star_exact_R28.py`: **PASS**
- `certify_neutron_R28.py`: **PASS**


- Exact six-leaf maximum Gram eigenvalue: **12** across 7 sectors.
- Stationary seven-spin saturation (floating-point regression): 12; exact value 12 in proof.
- Complex-weighted six-leaf star regression cases: 24.
- Independent 8-spin Hermitian XXZ subgraph: 13 induced pyrochlore bonds.
- Stationary Gibbs/ground-state single-site second-moment checks: 32.
- Finite-energy neutron momentum-window checks: 64.
- Finite Fourier Parseval maximum absolute residual: 1.110e-16.
- General complex 8x8 unitary-mode Parseval maximum residual: 2.776e-17.
- Independently checked neutron upper-bound exceedances: 0 beyond numerical tolerance.
- Historic `run_all.py`, `higher_moments.py`, `exact_integer_moments.py` datasets and code are retained but **not rerun in this QSI-28 pass**. Previous claimed results have not been replaced with new measurements.

## PDF and archive

- `main.pdf`: **28** pages A4 portrait; `supplement.pdf`: **25** pages A4 portrait; combined searchable `QSI_FULL_A4.pdf`: **53** pages.
- Every page checked for A4 size and content within page bounds; selected new theorem pages rendered and inspected.
- All final LaTeX compilations: no undefined citations/references, no overfull boxes.
- Payload SHA256 manifest generated from final files and verified against ZIP members.

## NOT CLOSED — distinct physics and nonclaims

- Nonperturbative infinite-volume deconfined microscopic U(1) Coulomb phase at fixed nonzero $Jpm$; gapless photon pole with nonzero residue; magnetic dual monopole/vison state identified in the original XXZ spectrum.
- Uniform per-momentum neutron spectral-tail bound at arbitrary temperatures and disorders without additional spatial correlations.
- Experimental neutron cross-section normalization (nonideal local moments, $g$-tensor, magnetic form factors, other spin components, resolution), and general nonorientable electromagnetic boundary conditions.
- Infinite-volume constants for unbounded i.i.d. Gaussian exchange samples without an almost-sure uniform bound on $Jstar$.
- Global existence of an ordinary Bloch momentum under an arbitrary Z2 seam; the all-unitary mode sum rule is asserted only in the mathematically defined unitary basis.

**FINAL QSI-28 judgment:** CLOSED for the six exact finite-volume theorem statements above; no claim of an original-microscopic thermodynamic Coulomb phase.
