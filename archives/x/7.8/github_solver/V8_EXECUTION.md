# V8 actual external solver evidence — 12 December 2026 KST

Public generic solver repository: https://github.com/jpk5jm748g-hash/miracle-solver, branch qe-bulk-sic-benchmark-20261202. No unpublished manuscript or research geometry was published. Standard Ubuntu public runners, no paid runner, no Deepnote.

## Completed last DFPT job
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48909915435 : completed/success, 2026-12-12 01:16:56 UTC. Commit 238064a794227d3ba06ddf04e7cb27bbd623d91f.
- Artifact 16588274371, raw `qe_run_48909915435_120_k12_q010.zip`, SHA-256 `ef2f8060e2e8c695da1683a00dbaeded126bb9f05b0633de4829a08d83a056c7` matches GitHub. Original QE 7.6 environment and UPF digests inside. All SCF, Gamma DFPT, DYNMAT and q0.10 output JOB DONE, nonempty finite-q dynamical matrix. No anharmonic calculation, full BZ mesh or surface slab claim.

## Generic 3D FEM benchmark
- First run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48915948274, commit ba9b25fc6edbf565bb9175f45d47cd3f2b43e005, artifact 16590614691, `fem_run_48915948274.zip`, SHA-256 `ed965821c5ced6597262ddee5debc48e3562bf1c2669c4f9763c308a2e1f85d7`. Although GitHub displayed success, log contained `TypeError: Object of type int32 is not JSON serializable`; the pipeline masked the error and results.json was truncated. Classified FAILED EVIDENCE. Original retained.
- Fixed workflow: cast mesh integers, set pipefail, require nine valid rows. Commit e9c0d4023a0a163aed0727b7d21c11e09168d7c0, workflow blob 81cb9778d79b4c64856542391567918fd1b0c15f.
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48916340605, completed/success. Artifact 16591341211, raw `fem_run_48916340605.zip`, SHA-256 `057fda20486fcf01cffe2b1824cc2758dad810aaa5ba12953203f402c9cb80de`, matches GitHub. Complete nine-case results.json, benchmark.py, commit, environment, and run.log. scikit-fem 11.0.0, NumPy 2.2.6, SciPy 1.15.3. Generic column only; no full 3D actual device or Maxwell simulation. All raw artifacts kept in local cumulative archive despite 14-day remote retention.
