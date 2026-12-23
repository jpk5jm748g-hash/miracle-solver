# Bose polaron V11 cumulative ledger — 2026-12-01 KST

## New results within their stated scope
- Fixed-N, fixed-L repulsive Gaussian strong-coupling ground-energy asymptotic through order sqrt(g); inverse-mass convergence to 1/(M+Nm) with O(g^-1/2) correction; ground injection weight O(g^-1/4); scalar flat holonomy suppression when localized in an interior well. These bounds are not uniform in volume.
- Original fixed-range interacting repulsive model: strictly positive volume-uniform exclusion margin from unit weight for every RF spectral atom, including each weak thermodynamic accumulation law; does not establish existence of a pole.
- Exact finite-time imaginary-time impurity displacement / curvature identity and finite-system spectral-gap error bound, plus arbitrary-time positive Gram-matrix bounds on atoms. Uniform infrared estimate still absent.
- Full condensation in the nonzero Gaussian long-range scaling sigma_B ~ L^alpha, alpha > 2/3; full energy and injection-law thermodynamic convergence in the distinct sigma_B=L sqrt(log(L/ell0)) scaling. Not a solution for a fixed-range interacting bath.
- Deterministic interacting continuum N=2 real-time calculation: 117649 modes; exact rational/guarded integer residual, preparation, rounding, and Gaussian Fourier tail estimates. Four time samples certified. Independent smaller sparse floating-point calculation is inside all four intervals, not itself a certificate.
- Same V6 subthreshold Borromean trimer: 2430-term correlated Gaussian trial, 2,953,665 pair elements verified by exact integer arithmetic. Trial Rayleigh quotient strictly between -0.000178125954567 and -0.000178125954566. Combined with inherited V10 lower bound: -0.122 <= E3 < -0.00017812. The Rayleigh interval does not enclose the exact ground energy from both sides.
- 2025 Cambridge public data: independent common-rate WLS fits to the three loss-derived contrast sets (33 points) and three direct Ramsey sets (30 points) on 1<t/t_n<=5.38. Rates 0.12748 +/-0.00656 and 0.57174 +/-0.01683; ratio 4.4848 +/-0.2659 under independent reported-error approximation. These are descriptive fits, not intrinsic pole widths, raw atom counts, shot-level covariance, or a multichannel recombination coefficient.
- GitHub Actions public-source availability check completed; DOI/DataCite/Handle 404, article/discovery endpoints 200, no target 2026 data acquired. See source access record.

## Remaining global proof obligations — NOT CLOSED
1. Fixed-range interacting ground-energy thermodynamic uniqueness (long-range scaling is a different model); dense/degenerate interacting thermal limits.
2. Uniform infrared dressed effective-mass control at fixed positive density, existence and uniqueness of general dressed dispersion; finite-volume strong-coupling saturation does not commute automatically with volume limits.
3. Existence or absence of nontrivial generic injection poles and exact resonance lifetime, with calibrated microscopic dynamical spectrum. Unit-weight exclusion is not existence or complete absence of atoms.
4. Fixed-range low-temperature interacting bulk ODLRO/BEC at general fixed density.
5. Narrow two-sided true trimer-energy interval; physical multichannel recombination operator and rate (not determined by the specified elastic Hamiltonian).
6. Dense interacting thermodynamic real-time dynamics with fully certified finite-size and numerical errors. V11 has a deterministic finite-volume continuum benchmark, not a thermodynamic calculation.
7. 2026 source dataset, raw shots and covariance, same-Hamiltonian calibrated strong-coupling experimental comparison. Published 2025 processed contrast measurements are independently fitted; no new measurement claimed.

## Verification and decisions
- Inherited V10 manifest: all 155 entries verified prior to modification. Legacy proofs, data, and results are retained but legacy codes were not all rerun.
- New V11 integer trimer and real-time codes actually executed, independent cross-check executed, public data fitting executed, rational trimer display endpoints checked, GitHub job log inspected.
- Local Python/NumPy integer arithmetic with overflow guards and exact fractions; SciPy is used for trial proposals, fitting, and an independent noncertifying cross-check. No specialized remote numerical solver execution is claimed.
- Chosen benchmark: finite continuum N=2, L=2pi, masses=1, sigma=2.5, interaction coefficients as stated in manuscript. Long-range scaling is explicit, not substituted for the original fixed-range bath. The experimental matching, time window, exponential fit, and independent pointwise error convention are explicit analyst choices.
- No physical conversion-efficiency functional defined; no arbitrary efficiency percentage. Full problem NOT CLOSED; no independent peer review claimed.
