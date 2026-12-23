# TOPO-QPIC R2 — proof register (28 November 2026)

**Global status: NOT CLOSED.** R1 retained in the cumulative manuscript. Ten additional theorems are proved in the stated model classes. No claim of material-specific hardware validation, universal 100% efficiency, or literature priority.

| R1 outstanding obligation | R2 proven/derived | Remaining certificate |
|---|---|---|
| Microscopic response | Kubo finite electric-dipole response, Gaussian smoothing bound, conservative dispersive Maxwell with gyroscopic response and damping (14.1) | Semiconductor electronic many-body response, locality/homogenization error, material data |
| Manufacturing | Exact H(curl) pullback under smooth bi-Lipschitz deformation, W perturbation and uniform contour gap (15.1) | Real process deformations, material uncertainty, measured covariance; topology-changing defects excluded |
| Open full-wave scattering | Bounded block Schur lifting (15.2), two-sided inverse plus uniform port residual (16.1), exact finite open reference and planar Maxwell solution and exact domain-wall mode (16.2) | 3D outgoing inverse/tail/PML/port certificate and actual topology-bearing geometry |
| Vector twist | Exact transverse-vector Maxwell (17.1) and two-mode Jones (17.2) transfer including mixing and endpoint sign | Curved, confined three-dimensional ribbon modal and radiation certificate |
| System optimum | Exact isolated drop-ring worst-case frontier (18.1), convergent compact-net global enclosure (18.2), restricted square-grid density and energy accounting | Feasible material/layout, pitch, loss, coupling, power, and clock data; actual certified global oracle |
| Logical protection | Ideal concatenated flagged-erasure threshold and half-diamond composition (19.1) | Physical entangling gates, loss flags, noise locality/correlation and resource budget |

## Execution status
- Deepnote project and two code blocks created; two run requests rejected by workspace concurrent-project quota. See `DEEPNOTE_RUN.json`. Neither R2 solver block was executed locally or remotely.
- Both local source files match the Deepnote content SHA-256 exactly; Python syntax parsed without executing the code. Exact fractional illustrations for the ring and erasure recurrence verified by standard rational arithmetic; no new numerical-solver data.
- R1 numerical data and log are retained, explicitly historical. R1 archive checksum manifest was verified before revision. The historical verification script output JSON filename was changed to match its R1 label; no recalculation.
- R2 PDF is cumulative; R1 body retained except revision metadata, historical labels, data availability text, and corrected first author for Möbius reference. The R2 theorem section is included by `r2_sections.tex`.
- The actual open Maxwell inverse bound is not automatically proved by any finite matrix calculation. Analytic sufficient conditions are distinct from hardware certificates.
