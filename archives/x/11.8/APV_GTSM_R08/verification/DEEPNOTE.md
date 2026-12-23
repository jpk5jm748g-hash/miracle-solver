# External execution record (2026-11-28 KST)

Existing running Deepnote CPU Basic machine (2 vCPU, 5 GiB): project `ff7936a7-d8a7-4b9e-abf8-1e19e0ecbd20`. Isolated APV notebook `b3976e99baea42d19ef577e63691d7e1` (no new machine, no other notebooks edited).

- Point-Coulomb + extraction corrected run `48a34784-8fb9-48e2-94f1-e1d2647510c4`: SUCCESS; completed 05:43:37 UTC; block `d2afd7645baf4c06a918df978a2757cd`; content hash returned by server `sha256:6590fe05f571aa481e3bf9950cd75dbc6f2a1862b29b7f654cf6ad9bbf607168`. Output transcribed in `data/point_deepnote.json`.
- Finite Gaussian charge Dirac BVP corrected run `1f4073ef-914a-4f7d-872d-a74f2be58cc4`: SUCCESS; completed 05:44:49 UTC; block `3b7d7007e5f840038482f24f0fbc9790`; content hash returned by server `sha256:e98ca9b158a9ef35f456d0ad1015c8ac1dd04b814093535c05ba151246c9500c`. Output transcribed in `data/finite_deepnote.json`.
- Superseded point run `4000ec16-f731-4ea2-a1a7-d573ad9df63c`: successful execution but the field conversion had a factor-of-100 error (5.142e14 instead of 5.142e12 mV/cm). Corrected, rerun and range-checked; obsolete results excluded.
- Superseded finite run `1300774d-629b-4665-b7ba-7b5b4f73457b`: ERROR, NumPy removed `trapz`; replaced by `scipy.integrate.trapezoid`; successful rerun.
- `series_check.py`: separately executed locally as a reproduction of an analytic Taylor bound, not an external solver. Floating arithmetic, not directed rounding. Raw outputs are retained as numerical evidence only. The finite Dirac BVP is not a neutral-cesium many-body computation or an interval-certified eigensystem.

Notebook URL can be obtained from the workspace with the IDs above. Server snapshot retention is limited; the JSON files preserve the substantive outputs.
- Final axial convention alignment run `a18df469-cc6e-4d64-b776-514bf454d072`: SUCCESS, completed 05:46:15 UTC. The manuscript uses standard $\gamma^5=i\gamma^0\gamma^1\gamma^2\gamma^3$ and $H_{SI}=+G_F Q_W\gamma^5\rho/(2\sqrt2)$. The earlier negative-sign benchmark convention was replaced; all absolute values and historical extraction remain identical. The delivered signed matrix elements follow the final run. Final block hashes: point `sha256:d3f75a084b3ee9a8880015e52f223a5560831c7106c386b9f1c8c8f607f7e123`, finite `sha256:f0125b2ce7c5476dbd5fd583013675f18b3c205036cc74dd7c43062565e08c26`. Prior successful runs listed above are superseded for signed outputs.

Notebook link: https://deepnote.com/workspace/hii-e7f7-ffee206c-a145-44f8-b639-d63a12fc34e0/project/AQS-R4-QuTiP-and-public-51-ion-validation-ff7936a7-d8a7-4b9e-abf8-1e19e0ecbd20/notebook/APV-GTSM-R01-isolated-Dirac-atomic-and-spectroscopy-verification-b3976e99baea42d19ef577e63691d7e1?utm_content=ff7936a7-d8a7-4b9e-abf8-1e19e0ecbd20
