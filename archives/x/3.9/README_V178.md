# V178 — Direct Hamiltonian Thermal Research

Han Jae Jun — Chungnam National University — 2026-11-06 KST

## Latest authority files

- `DIRECT_HAMILTONIAN_THERMAL_V178_CUMULATIVE_SOURCE.tex`: single cumulative LaTeX source.
- `DIRECT_HAMILTONIAN_THERMAL_V178_INTEGRATED_20261106.pdf`: A4 cumulative authority PDF, 504 pages.
- `V178_GAUSSIAN_CHAOS_INVARIANT_TRANSFER_ADDITION.tex`: new proofs (also included by authority source).
- `V178_APPENDIX_EXTRACT_20261106.pdf`: new proof, pages 503–504.
- `PROOF_AUDIT_V178_KO.md`: detailed proof ledger.
- `verify_v178.py`, `V178_VERIFICATION.json`: reproducible exact-symbolic checks.
- `STATUS_V178.csv`, `MANIFEST_V178.json`, `SHA256SUMS.txt`: status and integrity checks.

Prior cumulative PDF versions and prior standalone appendix extracts are excluded from this slim ZIP; historical LaTeX source fragments, referenced figures, and reproducibility scripts are preserved.

## New result and scope

For any fixed original periodic or reflected quartic graph at g>0, every *momentum-odd invariant* F in the complete Gibbs L² Koopman kernel obeys exact distributional first/third momentum-Gaussian-chaos relations. In particular, H3(F)=0 implies H1(F)=0, so F is orthogonal to the original heat current j (which occupies H1). Consequently d_N>0 implies H3(P_ker L j)≠0, even if that invariant has arbitrary higher odd Hermite components. An exact weighted solenoidal strain identity is added on its explicitly specified Sobolev/integrability domain.

**Physical status:** finite-volume local results CLOSED. Actual infinite-volume fixed-g Drude-zero, positive finite DC conductivity, and nonlinear N² Fourier hydrodynamics are NOT CLOSED. No mixing, ergodicity, effective scattering or kinetic closure was assumed.
