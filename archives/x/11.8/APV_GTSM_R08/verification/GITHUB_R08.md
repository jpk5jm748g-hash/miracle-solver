# GitHub provenance — R08, 13 December 2026 KST

## R07 completed/failed expanded benchmark recovered
Repository: `jpk5jm748g-hash/miracle-solver`, run 48934285188, commit `3bd225085d8a1322ed96b9750fc945cea1e00d69`. Public generic Cs benchmark, no unpublished research files uploaded.

| Job | Status | Artifact ID | Bytes | SHA-256 |
|---|---|---:|---:|---|
| 150503731600, large p2 | success | 16600476349 | 572955 | 81ee540293f80ef31587779c12e5b4529cf549c70ae32553d729538ca347a9da |
| 150503731234, small p4 | failure (assertion) | 16599539606 | 3366870 | 32bcee096adcc9346fc49dca4997c8e8e733ab197d5b8f07fe2bdd18aef32a9b |

Both original artifacts were downloaded and their SHA-256 matched the GitHub metadata; expiration 2027-03-12T05:05:21Z. CRC checks and comparison of all extracted members to their original archive bytes passed. Both original archives and all members, including the actual solver stdout, integral/operator matrices and available eigenpairs, are in `verification/github_r08/`. The failed job did not return an eigenpair archive. Its infrastructure job log showed:
```
2026-12-12T05:20:18.9472824Z Traceback (most recent call last):
2026-12-12T05:20:18.9481391Z   File "/home/runner/work/miracle-solver/miracle-solver/benchmarks/cs_dirac_active_ci_expanded.py", line 111, in <module>
2026-12-12T05:20:18.9482242Z     assert out['D_even']<1e-8 and out['W_even']<1e-16
2026-12-12T05:20:18.9483275Z            ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
2026-12-12T05:20:18.9483653Z AssertionError
2026-12-12T05:20:19.0006936Z ##[error]Process completed with exit code 1.
```
These are selected infrastructure log excerpts, not full infrastructure logs. The returned solver log files themselves are complete original archive members. Independent local matrix post-processing of the failed job's archived matrices is explicitly distinguished from a successful external job. No external response value was fabricated.

## New external core/parity benchmark (no returned results at snapshot)
- Run 49104913282, branch `public-benchmark/cs-dirac-active-ci-20261212`, workflow commit `083f2577350daf8548f376197c975a084c25ba2d`, script commit `7ea9151f33143d9530f9505b7a7d5bb243866565`.
- Job 151051199527 (shell, seven active electrons), job 151051199736 (quartet, five active electrons): in progress at the last observation; artifact list empty. No results counted, no output files claimed saved.
- Standard `ubuntu-latest`, 4 threads, 35-minute cap, Python 3.11, PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1. Workflow explicitly sets 90-day retention. No paid resources or Deepnote used in R08.
- Byte-verified Git blob for `code/cs_dirac_core_parity_ci.py`: `4dd5f8d52ed2ad1d2b6d247259f36545513ef538`; workflow `code/workflows/cs-dirac-core-parity-ci.yml`: `c4fa4e128a891c0399bf461180b4f3709109d731`.
- Source requests exact archived molecular specification and spinor coefficient data. These are pending outputs, not evidence of completed physical core or integral certification. Repository retention settings not separately changed.

https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934285188
https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/49104913282
