# V6 external solver evidence — 3 December 2026 KST

Repository: https://github.com/jpk5jm748g-hash/miracle-solver (public generic solver benchmark only). Branch `qe-bulk-sic-benchmark-20261202`; main unchanged. Standard hosted Ubuntu 24.04 runner, two MPI ranks, timeout 25 minutes, 14-day artifact retention. No paid runner requested; billing was not independently inspected. No Deepnote used. The previous failed run evidence remains in `EXECUTION.md`.

## Successful third attempt
- Commit `bcf47e0dc4e7784a1497099c41487b0aed15e042`, workflow blob `679043225010bc252e1cbc6febec8760704380d5`. The included `qe_v6_success.yml` matches that Git blob hash byte-for-byte.
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46993699065 ; job `143867242029`; API conclusion `success`. All steps including installation, UPF download/hash verification, SCF/DFPT and artifact upload passed.
- Pinned conda-forge build `qe=7.6=mpi_openmpi_hdb26816_104`. Original environment package lock (`environment.txt`), executable paths and runner info (`version.txt`) are in the artifact. PWSCF output reports v7.6. Both UPF digests match V5.
- Artifact `15666885568` downloaded and verified: archive SHA-256 `2de0f8f417e44e9d632461bd8704c3bd58f3a1007a34fa25a39aa4b309088698`, matches the API digest. Archive includes all three raw SCF/DFPT input/output pairs and dynamical matrices. It is retained here independent of the 14-day remote retention. UPF bytes themselves are not in the artifact; public URLs and hashes are retained in workflow and artifact.
- 40/320, 60/480, 80/640 Ry with unshifted 4, 6, 8 cubed k meshes. All three SCF and three Gamma DFPT outputs contain `JOB DONE.`. The raw acoustic modes and Born-charge-sum residuals are nonzero, and dielectric convergence is slow. `advance_v6.py` extracts raw values. Neither basis-set/mesh-limit certification nor experimental material validation is claimed. Model LO and surface estimates are computed separately, not raw QE outputs.

## Additional refinement
- Commit `4184f2724ee6a4db794f6fb5e46593934e40baa9`, workflow blob `337606e822de80f70674faaf64201bdaceb99ec6`; included `qe_v6_refinement.yml` matches blob hash. 100/800, 120/960 Ry, 10/12 meshes, Gamma dynmat ASR/LO postprocessing and finite q=0.05/0.10 in the QE input convention.
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46994103057 ; last observed API status `in_progress`, conclusion null. No result from this run used, no artifact retrieved, no claims about completed values. This record is an evidence snapshot, not an assurance of later success.
