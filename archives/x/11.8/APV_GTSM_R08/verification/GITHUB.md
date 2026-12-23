# Actual public GitHub Actions verification, 2026-11-30

Repository: jpk5jm748g-hash/miracle-solver. Isolated branch public-benchmark/cs-apv-table-2021, no merge to main. Only public/generic benchmark code and published inputs; no private manuscript uploaded. Standard ubuntu-latest runners, not larger paid runners.

## Published table arithmetic
Run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46362650658
Commit: 7c12c08a0f35f8c239f30af0137666d14f05c100
Job: 141661074852. Conclusion: success. Python 3.14.4.
Artifact ID 15350403572, API-reported SHA-256 4d8f517533d6d9742f64aac7a77a4228a58eab603b100916e1a9ee1445c13e0d.

## Scalar X2C HF / UMP2
Run: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46362872161
Commit: dbaffef2e5e53938a10eeb32cd645fa6c998b06c
Job: 141661773025. Conclusion: success.
Python 3.11.18; PySCF 2.8.0; NumPy 2.4.6; SciPy 1.17.1; h5py 3.16.0.
Source blob: cdaff14a05023b27a99d4a92d937d8bc24e9354c
Source: https://github.com/jpk5jm748g-hash/miracle-solver/blob/dbaffef2e5e53938a10eeb32cd645fa6c998b06c/benchmarks/cs_all_electron_x2c.py
Artifact ID 15350488438, API-reported SHA-256 11ba96e9cb7ad43ea4101527a6b2c6c416fec8a9a56552b89fe129831313dc72.

Both job conclusions and stdout inspected. Artifact digests are reported metadata, not independently downloaded ZIP hash measurements. JSON data in this package transcribe the job outputs. The successful electronic energy regression is not a four-component RCCSDT APV amplitude calculation.
