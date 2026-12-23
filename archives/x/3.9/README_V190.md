# Direct Hamiltonian Thermal Transport — cumulative V190

**Han Jae Jun · Chungnam National University · 2026-11-19 (KST)**

The current cumulative English A4 article is `DIRECT_HAMILTONIAN_THERMAL_V190_INTEGRATED_20261119.pdf` (533 pages). All earlier mathematical modules are retained in the cumulative LaTeX file and its `Vxxx_ADDITION.tex` dependencies. This ZIP retains source, figures, verification code, current PDF, and Korean audit, omitting superseded integrated PDF copies.

## New exact local result

`V190_SINGLE_SITE_KOOPMAN_UNIQUE_CONTINUATION_ADDITION.tex` proves that an L2 Koopman eigenobservable on the original g>0 deterministic pinned quartic graph, independent of even a single momentum variable, must be a constant (at eigenvalue zero) or identically zero (at nonzero frequency). Consequently each nonconstant invariant requires every site's momentum, in the strict conditional-variance sense. This is strictly stronger than V189's omitted-layer theorem. The result is sharp against the original harmonic limit g=0.

## Verification

`python verify_v190.py` performs 19,106 finite algebra and actual periodic/reflected-graph checks. It is not a certificate of mixing or nonlinear Fourier law. `V190_VERIFICATION.json` stores test scope; `PROOF_AUDIT_V190_KO.md` is the detailed local proof ledger. `SHA256SUMS.txt` and the ZIP manifest record file hashes.

Reproduce with three passes of:

```sh
pdflatex -interaction=nonstopmode -halt-on-error -jobname=RECOMPILED DIRECT_HAMILTONIAN_THERMAL_V190_CUMULATIVE_SOURCE.tex
```

Only the third-pass PDF is expected to have settled cross-references and the full table of contents. Original 3D D_g=0, finite positive DC conductivity and the N2 Fourier hydrodynamic limit are **NOT CLOSED**.
