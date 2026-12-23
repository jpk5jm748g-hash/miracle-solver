# V7 actual external solver evidence — 12 December 2026 KST

Public repository: https://github.com/jpk5jm748g-hash/miracle-solver
Branch: qe-bulk-sic-benchmark-20261202
Only generic public SiC benchmark inputs and workflows were placed there. No unpublished manuscript was uploaded. Standard public Ubuntu 24.04 runners, pinned conda-forge QE 7.6 `mpi_openmpi_hdb26816_104`. No paid runner, no Deepnote.

## Retrieved V6 refinement
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/46994103057
- Commit `4184f2724ee6a4db794f6fb5e46593934e40baa9`
- Final status completed / cancelled (25-minute timeout); updated 2026-12-02 23:48:19 UTC.
- Artifact ID 15667557157, downloaded `qe_run_46994103057.zip`, SHA-256 `d5fc43c467e04d55407ed63879c71bae047c98c68cdba10562411ae2e5bd1520` matches remote artifact digest.
- 100 Ry / k10: SCF, Gamma DFPT, ASR dynmat, q0.05 and q0.10 all JOB DONE; 120 Ry / k12: SCF, Gamma DFPT, ASR dynmat and q0.05 JOB DONE. q0.10 incomplete; empty dynamical matrix. Do not use that output as a finished result.

## New independent job matrix
- Run https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48909915435
- Commit `238064a794227d3ba06ddf04e7cb27bbd623d91f`
- Workflow `qe-bulk-sic-independent-20261212.yml` preserved; Git blob verified `1dfae4226177c895c9f4cbc2a78584c72e6eb0ef`.
- Job 150422343550, 120 Ry/k10 Gamma: completed/success. Artifact 16587372414; `qe_run_48909915435_120_k10.zip` SHA-256 `8bad78c4d1f940b72fdf20ff7a9e2c3e9bf1018d2b325e48a23b903089150bfc`, matches remote artifact digest.
- Job 150422344239, 100 Ry/k12 Gamma: completed/success. Artifact 16587367471; `qe_run_48909915435_100_k12.zip` SHA-256 `db114ec5e596bb0e25dfa5e9b5a1f9f72077426aef1314c3b5d0a49a0c891d16`, matches remote artifact digest.
- Job 150422343075, 120 Ry/k12 q0.10: in progress at last evidence query; no completed artifact was available, no result claimed. This is a submitted external job, not a promise of later autonomous research delivery.
- Original solver inputs, outputs, dynamical matrices, environment manifests and UPF SHA-256 preserved inside the downloaded evidence archives. The public artifacts have a 14-day retention policy; the downloaded bytes remain in the cumulative ZIP.

## Limits
No anharmonic linewidth, surface slab, converged full BZ response, proof-assistant run, FEM or independent real-device Maxwell run in this revision. New interval and exact rational calculations were performed locally in Python, not relabeled as external professional solver runs. The independent cutoff/mesh data are finite-discretization convergence diagnostics, not rigorous material error bars.
