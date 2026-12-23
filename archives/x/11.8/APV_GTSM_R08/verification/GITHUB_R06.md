# R06 external solver provenance — 2026-12-12 KST

Repository: `jpk5jm748g-hash/miracle-solver` (public; authorized push permission confirmed). Separate branch `public-benchmark/cs-dirac-active-ci-20261212` from `main`; no merge. Only a standard generic public Cs active-space Dirac-Coulomb benchmark and workflow were posted; no unpublished manuscript, theorem, or research data were uploaded. The illustrative Gaussian radius and weak charge are public-model benchmark parameters already used by R03. `ubuntu-latest` standard public runners, two numerical-library threads, 12-minute per-job cap; Python 3.11, PySCF 2.8.0, NumPy 1.26.4, SciPy 1.13.1 pinned. No Deepnote or paid compute. The workflow does not use any private data.

- Script commit: `7ed1cd01b64554603db8018c41cfe91c00632f6a`.
- Workflow commit: `22f1bffc2ce3b3cde2af4cb6195804c7ba1676e8`.
- `code/cs_dirac_active_ci.py`: blob `9a432a9ca8e24b4dc6c55f5c941ddd37b3af9bbd`.
- `code/workflows/cs-dirac-active-ci.yml`: blob `7f9e4d25f9958a6d34b2c6e24c00f7e1b285de29`.
- Both local source blobs were independently verified by `git hash-object` against the exact connector-returned blob SHA at the workflow commit. Source syntax compiled locally; the specialist numerical solver was not run locally.
- [Actions run 48916036162](https://github.com/jpk5jm748g-hash/miracle-solver/actions/runs/48916036162), triggered by workflow commit. Latest jobs observation in this session: both IN_PROGRESS, dependencies installed successfully, numerical step in progress, artifact upload pending.

| Job ID | Basis | Last observed state |
|---|---|---|
| 150443145706 | ano-rcc@6s5p3d1f + diffuse s/p | IN_PROGRESS |
| 150443145996 | ano-rcc@7s6p4d1f + diffuse s/p | IN_PROGRESS |

At 11:05:42–43 KST, decoded job log retrieval returned HTTP 404 `BlobNotFound` for both job IDs, so no output or artifact was available to include. A submitted run is not a completed calculation; neither success nor failure of the numerical step can be inferred. No new Cs amplitude, eigenvalue, or solver residual is reported. `verification/github_r06/status_snapshot.json` records the observed states and retrieval errors. This package does not purport to contain unreturned logs or artifacts. The historical R01–R05 external result files remain intact.

Even a successful run would establish only three-electron active-space CI with 52 electrons frozen, not four-component all-electron RCCSDT, a full basis/excitation certificate or matched QED/electroweak response. The code is a conventional finite-space independent benchmark, not a certified physical 7s assignment or binding-energy proof. Active orbital selection is based on numerical weight/energy diagnostics; Gaussian weak quadrature and floating eigenpair residuals are not interval enclosures. No correlated ionic threshold is computed in this run.
