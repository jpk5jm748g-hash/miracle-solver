# R07 GitHub provenance — 12 December 2026 KST

## Recovered R06 outputs (original bytes)
Repository: `jpk5jm748g-hash/miracle-solver`, standard public GitHub runner. Run 48916036162, workflow commit `22f1bffc2ce3b3cde2af4cb6195804c7ba1676e8`.

- Small job 150443145706: success; artifact 16591870416, 8195 bytes; SHA-256 `40ff3857d5ce7cd635f1c9675b551ee6d418db9b04f03bac6aaf0dba7fbe99cc`.
- Large job 150443145996: cancelled; artifact 16592260062, 7824 bytes; SHA-256 `82249e8861682044309141a5ce05f53390126697b1fcb38fdcadefff6309e432`. Converged ionic DHF output only; no CI amplitude. The full GitHub job log explicitly reports `The operation was canceled.` The cancellation mechanism beyond that observation was not independently verified.
- Both artifact records had expiration 2027-03-12T01:56:23Z (90-day retention on the original run); both ZIPs downloaded and checked against metadata, CRC verified, exact solver stdout and JSON extracted. Full original solver logs are included. The infrastructure job logs were inspected for upload/digest and cancellation messages; selected excerpts are below, not complete copies of the infrastructure logs. No missing matrix data were fabricated.

```
2026-12-12T02:06:49.9581911Z SHA256 digest of uploaded artifact zip is 40ff3857d5ce7cd635f1c9675b551ee6d418db9b04f03bac6aaf0dba7fbe99cc
2026-12-12T02:06:50.3415635Z Artifact cs-dirac-ci-ano-rcc@6s5p3d1f.zip successfully finalized. Artifact ID 16591870416
2026-12-12T02:08:38.7784881Z ##[error]The operation was canceled.
2026-12-12T02:08:39.4616795Z SHA256 digest of uploaded artifact zip is 82249e8861682044309141a5ce05f53390126697b1fcb38fdcadefff6309e432
2026-12-12T02:08:39.7573016Z Artifact cs-dirac-ci-ano-rcc@7s6p4d1f.zip successfully finalized. Artifact ID 16592260062
```

## New expansion (not a returned numerical result)
Run 48934285188, isolated branch `public-benchmark/cs-dirac-active-ci-20261212`, no merge or unpublished manuscript uploaded. Script commit `58d0274cc10c1160ef9728700543978ad3b5b108`; workflow commit `3bd225085d8a1322ed96b9750fc945cea1e00d69`. Local source blob `2c407514cefa784f3ac6be0e85c4df7e3d90e707`; workflow blob `ba630fbb66e579f6d32bffa37813636d77568271`, both byte-verified. Standard `ubuntu-latest`, 4 threads, Python 3.11, PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1. Explicit 90-day retention, 30-minute cap. The new generic public solver benchmark includes matrix output and three quadrature resolutions. No Deepnote or paid compute.

Jobs 150503731234 (smaller basis, 4 p multiplets) and 150503731600 (larger basis, 2 p multiplets) both installed dependencies and were running numerical step at final inspection. No artifacts listed for this new run at that observation. These are pending jobs, not completed results, and no unreturned logs or matrices are claimed preserved. Historical R06 source and workflow retained unmodified for provenance; 90-day retention is explicit in the new workflow, with original artifact expiry verified. Repository retention settings were not separately modified.

https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48916036162
https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934285188
