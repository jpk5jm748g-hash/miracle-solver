# Direct Hamiltonian Thermal Transport — V201

This cumulative English LaTeX/PDF package retains the original deterministic 3D pinned quartic model and the two original graphs. New results are in `V201_ALL_ORDER_CORRECTORS_STATIC_LOCALITY_ADDITION.tex` and the final appendix PDF. The entire prior body is retained. G1–G3 remain NOT CLOSED.

- `verify_v201.py`: exact integer expansion of the full physical quartic-edge momentum recurrence, independent edge/vertex implementations, exact Wick norms, rational Gram checks and finite graph-ball checks. Run `python verify_v201.py` in the package directory (Python 3 standard library only). It writes `V201_VERIFICATION.json`. It does not integrate the actual positional Gibbs density or simulate long-time transport.
- `STATUS_V201.csv`, `PROOF_AUDIT_V201_KO.md`: local proof scope and unresolved endpoints.
- Compile the cumulative TEX three times with `pdflatex -interaction=nonstopmode -halt-on-error -file-line-error DIRECT_HAMILTONIAN_THERMAL_V201_CUMULATIVE_SOURCE.tex` from the package root (TeX Live, dependencies listed in the source). Older warnings are inherited, not an assertion of complete manuscript-wide visual revision.
- `SHA256SUMS_V201.txt`, `MANIFEST_V201.json`: hashes of retained and newly produced payload entries; the manifest and hash list exclude themselves to avoid a cyclic checksum.

The static auxiliary diffusion is used solely for the Gibbs covariance estimate, not as the physical Hamiltonian dynamics.
