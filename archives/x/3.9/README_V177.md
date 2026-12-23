# V177 — Direct Hamiltonian Thermal Research

Han Jae Jun — Chungnam National University — 2026-11-06 KST

## Latest artifacts

- `DIRECT_HAMILTONIAN_THERMAL_V177_CUMULATIVE_SOURCE.tex`: single cumulative authority LaTeX source.
- `DIRECT_HAMILTONIAN_THERMAL_V177_INTEGRATED_20261106.pdf`: single cumulative 502-page A4 paper.
- `V177_ONE_SIDED_DRUDE_MOM_AND_CERTIFIED_FLOW_ADDITION.tex`: new V177 proof, also included by authority source.
- `V177_APPENDIX_EXTRACT_20261106.pdf`: new proof pages 500–502.
- `PROOF_AUDIT_V177_KO.md`: explicit Korean lemma-by-lemma proof ledger.
- `verify_v177.py`, `V177_VERIFICATION.json`: reproducible auxiliary test and results.
- `STATUS_V177.csv`: current proof status.
- `MANIFEST_V177.json`, `SHA256SUMS.txt`: reproducibility and hash audit.

Older cumulative PDFs, prior proof-extract PDFs, auxiliary build files and historical archive ZIPs are intentionally omitted. Historical source fragments and referenced figures are retained.

## Main result

The original quartic Hamiltonian, Gibbs current and both graph topologies admit a one-sided positive-probability Drude upper certificate **without** the unquantified V176 infrared remainder. Median-of-means reduces the number of independent Gibbs initial states for almost sure **reconstruction** of the unknown bulk Drude mass to `O((log n)^4)` per row. A deterministic Hamiltonian-energy/ODE-residual inequality gives an explicit numerical simulation handoff if validated trajectories and sampling-law enclosures are supplied.

**Status:** mathematical V177 subresults CLOSED, physical Drude-zero `D_g=0` NOT CLOSED, positive finite DC NOT CLOSED, nonlinear `N^2` Fourier law NOT CLOSED. No statement equates reconstruction with vanishing.
