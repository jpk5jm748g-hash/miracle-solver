# R05 GitHub provenance (2026-12-03 KST)

Repository: `jpk5jm748g-hash/miracle-solver`, public benchmark branch `public-benchmark/cs-apv-table-2021`. Only generic public atomic calculations were uploaded, never the manuscript or unpublished research. GitHub-hosted `ubuntu-latest`, 2 numerical-library threads, standard free public runners. No private paid runners, Deepnote, or remote compute for elementary tests.

| Run | Commit | Jobs and outcome |
|---|---|---|
| [47008320050](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47008320050) | `e5075468104cce2ad10ad3bd35d562ace1e9e758` | 143919304339 (18 frozen), 143919304759 (23 frozen), FAILED at EOM intermediate: `ValueError: not enough values to unpack (expected 4, got 3)` in PySCF 2.8 numpy_helper.einsum with NumPy 2.4.6; CCSD cores converged. |
| [47008506026](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47008506026) | `f635355931aa9097529aef540c006136825d6c86` | 143919938897 (18 frozen), 143919939110 (23 frozen), SUCCESS 2/2. |
| [47008785572](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/47008785572) | `4857e5d5230ed78893a4e8bd1b92f689aeaa0ae3` | 143920911757 (18 frozen), 143920911259 (9 frozen), 143920911793 (0 frozen), SUCCESS 3/3. |

Successful environment: Python 3.11.18, PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1. The original failure and successful reruns are distinct; incidental prior table workflow runs not counted as new scientific results. All 5 successful EOM jobs returned negative target energies, angular-component weights and native residual diagnostics. EOM is non-normal and truncated, so these diagnostics do not establish a rigorous eigenvalue or weak-amplitude bound.

Exact Git object hashes of archived sources checked against connector fetches:
- `code/cs_eom_ea.py` 0702ab542df426b8c7535f18cb3a17d5621014fb
- `code/cs_eom_ea_sp.py` edfbbffddb19317fed09d969e31867f22366747e
- `code/workflows/cs-eom-ea.yml` bc26bad120890fff3d7cb0bafe159aaf2bd76ba4
- `code/workflows/cs-eom-ea-sp.yml` 6c80725fa5de195b0dda91642dee0ed1f5a465ac

Original GitHub artifact bytes archived under `verification/github_r05/` (SHA-256 matches GitHub metadata, and each ZIP CRC test passed). Extracted stdout and JSON preserved, including initial errors. Artifact IDs and digests:

| ID | SHA-256 | Local file |
|---|---|---|
| 15673811904 | f998fb15883536ea5023065b22c94e75a62bd2ad155b73df7d0379b0707709e0 | cs-ea-frozen-23-initial-github.zip |
| 15672338434 | eb511b5a783304d60ebb8d871c5f810cae7d9287387c37d94d78dddffd48b9ee | cs-ea-frozen-18-initial-github.zip |
| 15673637763 | fbea7602edafd62b4ddcc3a8581df938b1bf5bfee45abd3736a039b78dbd5112 | cs-ea-frozen23-github.zip |
| 15671784144 | a78f9136c41784baacc1e87972822e996fad1da8a783b3c13a424e3df6125d45 | cs-ea-frozen18-github.zip |
| 15673733034 | 4960d6cb59b70cb43b07b90fb42ca330ce0ceebee0c44247af316fccce235aa7 | cs-ea-sp-frozen18-github.zip |
| 15673153356 | 497cd48d6132346ed95a40ceb27d05b55486eb30280e99fedcc2ef2052f32c70 | cs-ea-sp-frozen9-github.zip |
| 15674075465 | 398f535e0c1deb7740cbb767e2cdbcb65ca99f0cd502f2c9786c0dc3c059da5a | cs-ea-sp-frozen0-github.zip |

The ZIPs retain original GitHub artifacts independently of expiration. `data/r05_spectral_summary.json` is a local derived summary, not a separate external calculation. NIST source: https://physics.nist.gov/PhysRefData/Handbook/Tables/cesiumtable5.htm ; 6s ground, 7s 18535.529 cm^-1, ionization limit 31406.46766 cm^-1, p-state degeneracy-weighted centroids. All absolute and relative errors are calculated in the same reference units. The no-frozen-core result has 54 reference electrons active and 55 electrons in attachment sector, not a four-component RCCSDT calculation.
