# V4 — Cumulative Local Proof Ledger

**Date:** 2026-11-23 (KST)  
**Author:** Han Jae Jun, Chungnam National University  
**Manuscript:** Nonequilibrium Exciton–Polariton Condensation, Coherence and Winding Stability on Twisted Rings  
**Output:** 28-page A4 English PDF, cumulative LaTeX, 13 vector figures, independent numerical certificates.

## CLOSED: exact local statements 1–14 retained from V1–V3

Items 1–14, their definitions, scopes, caveats, and certificates are preserved in `V3_STATUS_HISTORY.md`. The original V3 all-mode low-frequency Routh interval certificate and the high-frequency Gershgorin bound were rechecked by re-running `verify_continuum_v3.py`. Symbolic V1/V2 scripts were also rerun. This does not change the physical scopes stated in the V3 ledger.

## CLOSED: newly proved, expressly delimited V4 results

**15. Stochastic common-phase gauge and pathwise topological stability.** For the *specified* Stratonovich continuum SPDE driven by a single scalar Brownian rotation `i sqrt(2 eps) Psi o dB`, the exact solution equals `exp(i sqrt(2 eps) B_t)` times the deterministic V3 solution, for every eps >= 0. Its Itô form includes the mandatory `-eps Psi` drift. Consequently the V3 stable nonzero selected-component orbit remains stable pathwise and retains odd-exchange winding 7.5 for all time. Exact stationary-orbit coherence has multiplier `exp(-eps |tau|)` and pure-carrier Lorentzian FWHM `2 eps` in angular-frequency units. The statement does **not** apply to independent spatial amplitude/gain noise.

**16. Exact finite-cutoff quantum Lindblad charge decomposition.** For any U(1)-covariant finite-Fock-cutoff Lindblad generator `L0(t)`, even under time-dependent drive, adding collective number dephasing `2 eps D[N]` multiplies the charge-q propagator by `exp(-eps q^2 (t-s))`. The propagator remains completely positive and trace preserving. For a U(1)-invariant state, first-order optical regression acquires `exp(-eps (t-s))` while normally ordered second-order number regression remains exactly unchanged, including finite delay. Charge-invariant number statistics remain unchanged. Fixed-phase coherent drives are outside the covariance hypothesis.

**17. Three-torus nonautonomous pump corollary.** For positive, three-frequency quasiperiodic **incoherent** pump trajectories preserving U(1) covariance, the exact charge-sector factorization continues without an adiabatic approximation or small-amplitude requirement. The classical common-phase stochastic gauge also commutes with prescribed T³ pump trajectories on the reservoir. This does not assert full nonlinear V3 stability for arbitrarily driven pumps.

**18. Infinite-mode Gaussian OU covariance and coherence.** For the *linearized* V3 stable nonzero longitudinal Fourier modes, with a specified spatially Gaussian-smoothed trace-class white-noise spectrum `2 eps exp(-a k_j^2) Q` (a>0, Q positive semidefinite), the unique stationary centered Gaussian law has full 3×3 density–phase–reservoir covariance `C_j` solving the Lyapunov equation and resolvent spectral density `S_j(w)`. The convergence is valid across **all** nonzero Fourier modes, producing samples in H^s for every finite s. A separately specified independent zero-mode Brownian phase produces an exact spatiotemporal **fixed-amplitude phase-reconstruction** coherence formula. This result is not a theorem that full nonlinear stochastic polariton fields are Gaussian, nor a direct quantum g2 measurement formula.

**19. Full cross-spectrum inverse-noise theorem.** For known M_j, a, and eps>0, a fully resolved complex 3×3 cross-spectrum at any real frequency uniquely recovers the noise matrix Q by inverse-resolvent multiplication. No assertion is made that optical intensity-only measurements contain the requisite amplitude/phase/reservoir cross spectra.

## Independent executed checks

- `verify_exact.py`: **PASS**, inherited exact algebra and numeric checks.
- `verify_extension.py`: **PASS**, inherited V2 symbolic and inverse-spectrum checks.
- `verify_continuum_v3.py`: **PASS**, inherited directed interval Routh + all-high-mode Gershgorin certificate; strict Re λ < -1/25 away from the global phase.
- `verify_gaussian_v4.py`: **PASS**, 160 nonzero Fourier modes and 9-level Fock-space numerical check. Maximum relative Lyapunov residual **1.1949404587e-14**; maximum inverse-noise residual **3.1941488716e-15**. Quantum g1 factorization maximum absolute difference **4.7844415657e-16**, g2 unchanged within **2.2204460493e-16**. Full finite-Fock generator dephasing commutator Frobenius norm **4.1220836146e-13**. Stationarity residual **5.1237226105e-17**.
- `verify_t3_dephasing_v4.py`: **PASS**, independently time-ordered three-frequency pump over 24 finite steps. Charged regression propagation factorization error **2.9895683047e-17**; number-sector deviation **0.0** in double precision.
- V4 design-only Gaussian sample: eps=0.02, spatial smoothing a=0.06, q0=0.3, Q=[[1,0,-0.25],[0,0.35,0],[-0.25,0,0.8]]; |g1(L/2,0)|=**0.9376718891**, |g1(0,5)|=**0.9534652540**. These are dimensionless model outputs, **not material measurements**.
- PDF: compiled **28 A4 pages** from cumulative LaTeX with no LaTeX overfull box warnings, 13 PDF vector figures, all internal references resolved, text bounds checked.

## Physical scope and interface ledger

1. Original exciton–photon Hamiltonian and reservoir mean-field reduction remain separate from the exactly solvable finite-cutoff Lindblad benchmark.
2. Global phase dephasing is a collective pure-phase channel; its exact topological protection does not establish no-slip dynamics under general space-dependent stochastic gain or amplitude forcing.
3. The Gaussian OU theorem is linear-response exact, with a prescribed trace-class bath covariance, and is not an exact non-Gaussian phase-transition theory or an ab initio material-specific noise derivation.
4. A three-dimensional pump phase torus is a parameter space. Polarization swap and annular/solid torus geometry are engineering/model input, not new spatial dimensions or evidence of a nonorientable semiconductor substrate.
5. Experimental device constants, absolute optical linewidth in physical SI units, native exciton–photon material noise matrix, microscopic strong-coupling-to-continuum error and disorder-driven rare-event lifetime are **not** measured or certified here.

**Overall:** 19 narrowly defined statements CLOSED in their declared mathematical models (14 inherited + 5 V4). No assertion of universal, device-specific experimental verification.
