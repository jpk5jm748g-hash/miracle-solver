# V9 external solver ledger — 12 December 2026 KST
Public generic benchmark branch: jpk5jm748g-hash/miracle-solver / qe-bulk-sic-benchmark-20261202. All new workflows specify public Ubuntu standard runners and 90-day artifact retention. No paid runner or Deepnote. No unpublished manuscript or exact research geometry sent to the public repository. Existing older 14-day workflows/settings were not modified; their prior artifacts are not extended retroactively. New artifacts are preserved independently of remote expiry.

| Run | Commit | Result | Artifacts |
|---|---|---|---|
| 48934524823 | 2ccf4ea1459ee57740e505fbfc50a9a078326dde | success; two coarse bulk q meshes | 16599588478 (40 Ry), 16599911145 (60 Ry) |
| 48934784148 | bf1fb74f0fcc8140d1f5326121c90d2cf57d3d8a | success; three connected-frame FEM cases | 16599768026 |
| 48934942032 | ff0ad75f5e12d013fb1058faad14bb81933b2935 | mixed: 60 Ry failed MPI initialization, 80 Ry completed all seven displacements | 16599344443, 16598994124 |
| 48935074903 | c510b9e49d00a1c9613e9c3ca99312f6e449f592 | success after OpenMPI ob1/TCP change; 14 completed displacement outputs | 16599709507, 16600220261 |

Runs: https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934524823 ; https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934784148 ; https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48934942032 ; https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48935074903 .

All seven original artifacts downloaded. SHA-256 verified against GitHub digests in advance_v9.py and v9_frozen_artifacts.json. Four exact workflow blobs verified by Git blob SHA, see v9_workflow_blob_check.log. The raw QE outputs, force matrices, FEM benchmark code and run.log, solver input and package environments are inside the original artifacts. QE 7.6 pinned build mpi_openmpi_hdb26816_104; FEM scikit-fem 11.0.0, NumPy 2.2.6, SciPy 1.15.3. Actual UPF hashes and upstream URLs in artifacts and YAML, not full UPF bytes. Full Actions wrapper stdout and repository-wide retention settings were not separately exported or changed; raw solver outputs, failure stderr and workflow files were saved. No actual full device, surface slab, linewidth or dense anharmonic BZ computation claimed. New remote expiry 12 March 2027 UTC as returned by GitHub.
